"""Offline fixtures for the test suite: GenBank records and a fake NCBI.

Nothing here touches the network. ``FakeNCBI`` stands in for
``Bio.Entrez._open`` and answers esearch / esummary / efetch requests from
in-memory fixtures, recording every request it receives.
"""

from __future__ import annotations

import io
import random
import threading
from dataclasses import dataclass, field
from typing import Callable, Optional
from urllib.error import HTTPError
from urllib.parse import parse_qs, urlsplit

from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from utils import reverse_complement


def make_cds(length: int = 300, seed: int = 7) -> str:
    """A deterministic coding sequence: ATG + random codons + stop."""
    rng = random.Random(seed)
    stops = {"TAA", "TAG", "TGA"}
    codons = []
    while len(codons) < length // 3 - 2:
        codon = "".join(rng.choice("ACGT") for _ in range(3))
        if codon not in stops:
            codons.append(codon)
    return "ATG" + "".join(codons) + "TAA"


FIXTURE_CDS = make_cds()
UTR5 = "GCCGCCACCGGTCAAGCTTG"
UTR3 = "GCGGCCGCTTTAAACCTAGG"

# Primers that bind FIXTURE_CDS: forward on the sense strand, reverse on the
# antisense strand.
FORWARD_PRIMER = FIXTURE_CDS[30:52]
REVERSE_PRIMER = reverse_complement(FIXTURE_CDS[220:242])
# A primer that binds nowhere in the CDS.
UNRELATED_PRIMER = "TTTTTTTTTTGGGGGGGGGG"


def make_genbank(
    accession: str = "NM_000001.1",
    taxid: Optional[str] = "9606",
    organism: str = "Homo sapiens",
    with_cds: bool = True,
    molecule_type: str = "mRNA",
    gene: str = "FIXG1",
) -> str:
    """Return a GenBank flat file for a small synthetic transcript."""
    seq = UTR5 + FIXTURE_CDS + UTR3
    base, _, version = accession.partition(".")
    record = SeqRecord(
        Seq(seq),
        id=accession,
        name=base,
        description=f"{organism} {gene} fixture gene ({gene}), mRNA",
    )
    record.annotations.update({
        "molecule_type": molecule_type,
        "topology": "linear",
        "data_file_division": "PRI" if taxid == "9606" else "ROD",
        "date": "01-JAN-2026",
        "accessions": [base],
        "sequence_version": int(version or 1),
        "organism": organism,
        "source": organism,
        "taxonomy": ["Eukaryota"],
        "keywords": ["RefSeq"] if accession.startswith(("NM_", "XM_")) else [""],
    })
    source_quals = {"organism": [organism], "mol_type": [molecule_type]}
    if taxid:
        source_quals["db_xref"] = [f"taxon:{taxid}"]
    record.features.append(
        SeqFeature(FeatureLocation(0, len(seq), strand=1), type="source", qualifiers=source_quals)
    )
    if with_cds:
        start = len(UTR5)
        record.features.append(
            SeqFeature(
                FeatureLocation(start, start + len(FIXTURE_CDS), strand=1),
                type="CDS",
                qualifiers={
                    "gene": [gene],
                    "translation": [str(Seq(FIXTURE_CDS).translate(to_stop=True))],
                },
            )
        )
    return record.format("genbank")


HUMAN_NM = make_genbank("NM_000001.1", "9606", "Homo sapiens")
MOUSE_NM = make_genbank("NM_000002.2", "10090", "Mus musculus", gene="Fixg1")
HUMAN_NOT_REFSEQ = make_genbank("AF000003.1", "9606", "Homo sapiens")
HUMAN_PREDICTED_XM = make_genbank("XM_000004.1", "9606", "Homo sapiens")
HUMAN_NO_CDS = make_genbank("NM_000005.1", "9606", "Homo sapiens", with_cds=False)
RAT_NM = make_genbank("NM_000006.1", "10116", "Rattus norvegicus")


def esearch_xml(ids: list[str]) -> str:
    id_xml = "".join(f"<Id>{i}</Id>" for i in ids)
    return (
        '<?xml version="1.0" encoding="UTF-8" ?>\n'
        '<!DOCTYPE eSearchResult PUBLIC "-//NLM//DTD esearch 20060628//EN" '
        '"https://eutils.ncbi.nlm.nih.gov/eutils/dtd/20060628/esearch.dtd">\n'
        f"<eSearchResult><Count>{len(ids)}</Count><RetMax>{len(ids)}</RetMax>"
        f"<RetStart>0</RetStart><IdList>{id_xml}</IdList>"
        "<TranslationSet/><QueryTranslation>fixture</QueryTranslation></eSearchResult>"
    )


def esummary_xml(docs: list[dict]) -> str:
    parts = []
    for d in docs:
        acc = d["accession"]
        parts.append(
            f"<DocSum><Id>{d['id']}</Id>"
            f'<Item Name="Caption" Type="String">{acc.split(".")[0]}</Item>'
            f'<Item Name="Title" Type="String">{d["title"]}</Item>'
            f'<Item Name="Length" Type="Integer">{d.get("length", 340)}</Item>'
            f'<Item Name="TaxId" Type="Integer">{d["taxid"]}</Item>'
            f'<Item Name="AccessionVersion" Type="String">{acc}</Item>'
            "</DocSum>"
        )
    return (
        '<?xml version="1.0" encoding="UTF-8" ?>\n'
        '<!DOCTYPE eSummaryResult PUBLIC "-//NLM//DTD esummary v1 20041029//EN" '
        '"https://eutils.ncbi.nlm.nih.gov/eutils/dtd/20041029/esummary-v1.dtd">\n'
        "<eSummaryResult>" + "".join(parts) + "</eSummaryResult>"
    )


def pmc_article_xml(pmc_id: str, body: str = "No primers here.") -> str:
    return (
        "<pmc-articleset><article><front><journal-meta>"
        "<journal-title>Fixture Journal</journal-title></journal-meta>"
        "<article-meta>"
        f'<article-id pub-id-type="pmid">{pmc_id}0</article-id>'
        f'<article-id pub-id-type="doi">10.0000/fixture.{pmc_id}</article-id>'
        f"<title-group><article-title>Fixture article {pmc_id}</article-title></title-group>"
        "<contrib-group><contrib><name><surname>Doe</surname><given-names>Jane</given-names>"
        "</name></contrib></contrib-group><pub-date><year>2024</year></pub-date>"
        "</article-meta></front>"
        f"<body><sec><p>{body}</p></sec></body></article></pmc-articleset>"
    )


@dataclass
class Request:
    utility: str
    params: dict[str, str]

    @property
    def db(self) -> str:
        return self.params.get("db", "")


@dataclass
class FakeNCBI:
    """Stand-in for ``Bio.Entrez._open`` backed by fixtures."""

    genbank: dict[str, str] = field(default_factory=dict)
    nucleotide_ids: list[str] = field(default_factory=list)
    nucleotide_docs: list[dict] = field(default_factory=list)
    pmc_search: Callable[[str], list[str]] = lambda term: []
    pmc_articles: dict[str, str] = field(default_factory=dict)
    # Called before each response; may raise (e.g. HTTPError 429).
    before_response: Optional[Callable[["Request"], None]] = None
    requests: list[Request] = field(default_factory=list)

    def __post_init__(self):
        self._lock = threading.Lock()

    def __call__(self, request):
        url = request.full_url
        parts = urlsplit(url)
        query = parts.query
        data = getattr(request, "data", None)
        if data:
            query = (query + "&" if query else "") + data.decode()
        params = {k: v[0] for k, v in parse_qs(query).items()}
        utility = parts.path.rsplit("/", 1)[-1].replace(".fcgi", "")
        req = Request(utility, params)
        with self._lock:
            self.requests.append(req)
        if self.before_response:
            self.before_response(req)
        body = self._respond(req)
        if req.utility == "efetch" and req.params.get("rettype") == "gb":
            # Biopython wraps text/plain responses (GenBank) in a text handle.
            return io.StringIO(body)
        return io.BytesIO(body.encode())

    def _respond(self, req: Request) -> str:
        if req.utility == "esearch" and req.db == "nucleotide":
            return esearch_xml(self.nucleotide_ids)
        if req.utility == "esummary" and req.db == "nucleotide":
            wanted = set(req.params.get("id", "").split(","))
            return esummary_xml([d for d in self.nucleotide_docs if d["id"] in wanted])
        if req.utility == "efetch" and req.db == "nucleotide":
            return self.genbank[req.params["id"]]
        if req.utility == "esearch" and req.db == "pmc":
            ids = self.pmc_search(req.params.get("term", ""))
            retmax = int(req.params.get("retmax", len(ids)))
            return esearch_xml(ids[:retmax])
        if req.utility == "efetch" and req.db == "pmc":
            pmc_id = req.params["id"]
            return self.pmc_articles.get(pmc_id, pmc_article_xml(pmc_id))
        raise AssertionError(f"Unexpected request: {req}")


def http_error(code: int, url: str = "https://eutils.ncbi.nlm.nih.gov/x?api_key=SECRET") -> HTTPError:
    return HTTPError(url, code, "Too Many Requests" if code == 429 else "Error", {}, None)


class FakeClock:
    """Thread-safe fake clock; ``sleep`` advances time instead of blocking."""

    def __init__(self, start: float = 1000.0):
        self._now = start
        self._lock = threading.Lock()
        self.sleeps: list[float] = []

    def __call__(self) -> float:
        with self._lock:
            return self._now

    def sleep(self, seconds: float) -> None:
        with self._lock:
            self.sleeps.append(seconds)
            if seconds > 0:
                self._now += seconds

    def advance(self, seconds: float) -> None:
        with self._lock:
            self._now += seconds


def max_in_any_window(times: list[float], period: float = 1.0) -> int:
    """Largest number of events inside any half-open window of *period*."""
    ordered = sorted(times)
    best = 0
    j = 0
    for i, t in enumerate(ordered):
        while ordered[j] <= t - period:
            j += 1
        best = max(best, i - j + 1)
    return best
