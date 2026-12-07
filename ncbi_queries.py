"""
NCBI / PubMed / PMC query helpers built on ``Bio.Entrez``.

Primer search targets PubMed Central (PMC) full text instead of PubMed
abstracts. Primers are extracted with direction-aware regex and verified
against the CDS before being returned.

Every E-utilities request goes through :data:`NCBI_CLIENT`, which

* sends the app-specific ``tool`` name with the caller's contact email,
* keeps each caller's credentials scoped to that request, and
* shares one thread-safe rate limiter across every visitor session in this
  process (3 requests/second without an API key, 10 per second per key).
  Retries count against the same limit.

The limiter is process-wide, which covers the current single-process,
single-replica deployment. Running several processes or replicas that share
an API key needs a coordinated (for example Redis-backed) limiter instead.
"""

from __future__ import annotations

import hashlib
import os
import re
import threading
import time
from collections import deque
from dataclasses import dataclass, field
from typing import Any, Callable, Mapping, Optional
from urllib.error import HTTPError, URLError

from Bio import Entrez, SeqIO

from utils import (
    extract_primers_with_direction,
    find_primer_on_either_strand,
    reverse_complement,
    verify_primer_pair,
    ExtractedPrimer,
)


# ── Constants ─────────────────────────────────────────────────────────

APP_TOOL_NAME = "rt_qpcr_gene_primer_finder"

UNKEYED_REQUESTS_PER_SECOND = 3
KEYED_REQUESTS_PER_SECOND = 10

DEFAULT_PMC_ARTICLE_BUDGET = 20

NCBI_POLICIES_URL = "https://www.ncbi.nlm.nih.gov/home/about/policies/"

# Supported organisms and their NCBI taxonomy IDs.
ORGANISM_TAXIDS: dict[str, str] = {
    "Homo sapiens": "9606",
    "Mus musculus": "10090",
}

CURATED_MRNA_PREFIX = "NM_"

# Biopython retries failed requests inside ``Entrez._open`` without passing
# through our limiter (and without any pause for HTTP 429/5xx). The shared
# client below owns retries instead, so every attempt is rate limited.
Entrez.max_tries = 1


# ── Errors ────────────────────────────────────────────────────────────


class NCBIRequestError(RuntimeError):
    """An NCBI request failed. The message is safe to show to users."""


class NCBIRateLimitError(NCBIRequestError):
    """NCBI kept throttling the request (HTTP 429) after every retry."""


class IneligibleTranscriptError(ValueError):
    """The fetched record is outside the human/mouse RefSeq mRNA scope."""

    def __init__(self, eligibility: "TranscriptEligibility"):
        self.eligibility = eligibility
        super().__init__(eligibility.message)


RATE_LIMIT_MESSAGE = (
    "NCBI is limiting requests right now (HTTP 429). "
    "Wait a few seconds and try again."
)

_SECRET_QUERY_PARAM = re.compile(r"(?i)\b(api_key|email)=([^&\s'\"<>]+)")


def redact_credentials(text: str, *secrets: str | None) -> str:
    """Remove API keys and email addresses from *text*."""
    redacted = _SECRET_QUERY_PARAM.sub(lambda m: f"{m.group(1)}=[redacted]", str(text))
    for secret in secrets:
        if secret:
            redacted = redacted.replace(secret, "[redacted]")
    return redacted


def user_facing_error(exc: BaseException, *secrets: str | None) -> str:
    """Return an error message that never includes request credentials."""
    if isinstance(exc, (NCBIRequestError, IneligibleTranscriptError)):
        return redact_credentials(str(exc), *secrets)
    if isinstance(exc, HTTPError):
        return f"NCBI returned HTTP {exc.code}."
    if isinstance(exc, URLError):
        return "Could not reach NCBI. Check the connection and try again."
    return redact_credentials(str(exc) or exc.__class__.__name__, *secrets)


# ── Rate limiting ─────────────────────────────────────────────────────


class SlidingWindowRateLimiter:
    """Allow at most *max_requests* in any window of *period* seconds.

    Thread-safe. Each caller reserves the next free slot while holding the
    lock, then sleeps outside it until that slot arrives, so concurrent
    sessions queue fairly without holding the lock while they wait.
    """

    def __init__(
        self,
        max_requests: int,
        period: float = 1.0,
        *,
        clock: Callable[[], float] = time.monotonic,
        sleep: Callable[[float], None] = time.sleep,
    ):
        if max_requests < 1:
            raise ValueError("max_requests must be at least 1")
        self.max_requests = max_requests
        self.period = period
        self._clock = clock
        self._sleep = sleep
        self._lock = threading.Lock()
        self._slots: deque[float] = deque(maxlen=max_requests)

    def acquire(self) -> float:
        """Block until a request may be sent. Returns the reserved slot time."""
        with self._lock:
            now = self._clock()
            slot = now
            if self._slots:
                slot = max(slot, self._slots[-1])
            if len(self._slots) == self.max_requests:
                slot = max(slot, self._slots[0] + self.period)
            self._slots.append(slot)
        wait = slot - now
        if wait > 0:
            self._sleep(wait)
        return slot


class NCBIRateLimiter:
    """Process-wide limits: one shared bucket without a key, one per key."""

    def __init__(
        self,
        *,
        unkeyed_per_second: int = UNKEYED_REQUESTS_PER_SECOND,
        keyed_per_second: int = KEYED_REQUESTS_PER_SECOND,
        clock: Callable[[], float] = time.monotonic,
        sleep: Callable[[float], None] = time.sleep,
    ):
        self.unkeyed_per_second = unkeyed_per_second
        self.keyed_per_second = keyed_per_second
        self._clock = clock
        self._sleep = sleep
        self._lock = threading.Lock()
        self._buckets: dict[str, SlidingWindowRateLimiter] = {}

    @staticmethod
    def bucket_id(api_key: str | None) -> str:
        # Hash keys so the registry never holds a raw credential.
        if not api_key:
            return "no-key"
        return "key:" + hashlib.sha256(api_key.encode("utf-8")).hexdigest()

    def limiter_for(self, api_key: str | None) -> SlidingWindowRateLimiter:
        bucket = self.bucket_id(api_key)
        with self._lock:
            limiter = self._buckets.get(bucket)
            if limiter is None:
                rate = self.keyed_per_second if api_key else self.unkeyed_per_second
                limiter = SlidingWindowRateLimiter(
                    rate, 1.0, clock=self._clock, sleep=self._sleep
                )
                self._buckets[bucket] = limiter
            return limiter

    def acquire(self, api_key: str | None) -> float:
        return self.limiter_for(api_key).acquire()


# ── Shared Entrez client ──────────────────────────────────────────────


_RETRYABLE_HTTP_CODES = {429, 500, 502, 503, 504}


def _read_text(handle: Any) -> str:
    raw = handle.read()
    if isinstance(raw, bytes):
        raw = raw.decode("utf-8", errors="replace")
    return raw


class EntrezClient:
    """Rate-limited, retrying wrapper around ``Bio.Entrez`` utilities.

    Credentials are passed per call (``email`` and ``api_key``) and are sent
    only with that request; Biopython's module-level defaults are never used
    or modified. ``api_key=None`` explicitly means "no key".
    """

    def __init__(
        self,
        limiter: NCBIRateLimiter,
        *,
        tool: str = APP_TOOL_NAME,
        max_attempts: int = 3,
        retry_backoff: float = 1.0,
        sleep: Callable[[float], None] = time.sleep,
    ):
        self.limiter = limiter
        self.tool = tool
        self.max_attempts = max(1, max_attempts)
        self.retry_backoff = retry_backoff
        self._sleep = sleep

    def _request(
        self,
        operation: str,
        parse: Callable[[Any], Any],
        credentials: Mapping[str, str | None],
        params: dict[str, Any],
    ) -> Any:
        email = credentials.get("email")
        api_key = credentials.get("api_key") or None
        request_params = dict(params)
        request_params.update(tool=self.tool, email=email, api_key=api_key)

        for attempt in range(1, self.max_attempts + 1):
            self.limiter.acquire(api_key)
            retry_reason: str | None = None
            try:
                handle = getattr(Entrez, operation)(**request_params)
                try:
                    return parse(handle)
                finally:
                    close = getattr(handle, "close", None)
                    if close:
                        close()
            except HTTPError as exc:
                code = exc.code
                try:
                    exc.close()  # release the error response's connection
                except Exception:
                    pass
                if code not in _RETRYABLE_HTTP_CODES or attempt == self.max_attempts:
                    if code == 429:
                        raise NCBIRateLimitError(RATE_LIMIT_MESSAGE) from None
                    raise NCBIRequestError(
                        f"NCBI returned HTTP {code} for an {operation} request."
                    ) from None
                retry_reason = f"HTTP {code}"
            except URLError:
                if attempt == self.max_attempts:
                    raise NCBIRequestError(
                        "Could not reach NCBI. Check the connection and try again."
                    ) from None
                retry_reason = "connection error"
            if retry_reason and self.retry_backoff > 0:
                self._sleep(self.retry_backoff * attempt)
        raise NCBIRequestError("NCBI request failed.")  # pragma: no cover

    # Convenience wrappers ------------------------------------------------

    def esearch(self, credentials: Mapping[str, str | None], **params: Any) -> dict:
        return self._request("esearch", Entrez.read, credentials, params)

    def esummary(self, credentials: Mapping[str, str | None], **params: Any) -> Any:
        return self._request("esummary", Entrez.read, credentials, params)

    def efetch_parsed(self, credentials: Mapping[str, str | None], **params: Any) -> Any:
        return self._request("efetch", Entrez.read, credentials, params)

    def efetch_text(self, credentials: Mapping[str, str | None], **params: Any) -> str:
        return self._request("efetch", _read_text, credentials, params)

    def efetch_genbank(
        self, credentials: Mapping[str, str | None], **params: Any
    ) -> SeqIO.SeqRecord:
        params.setdefault("rettype", "gb")
        params.setdefault("retmode", "text")
        return self._request(
            "efetch", lambda handle: SeqIO.read(handle, "genbank"), credentials, params
        )


NCBI_RATE_LIMITER = NCBIRateLimiter()
NCBI_CLIENT = EntrezClient(NCBI_RATE_LIMITER)


def _credentials(credentials: Mapping[str, str | None]) -> dict[str, str | None]:
    """Keep only the credential keys the client understands."""
    return {"email": credentials.get("email"), "api_key": credentials.get("api_key") or None}


# ── Data classes ──────────────────────────────────────────────────────


@dataclass
class CDSResult:
    """Holds everything extracted from a GenBank CDS feature."""
    accession: str = ""
    description: str = ""
    cds_dna: str = ""
    cds_start: int = 0
    cds_end: int = 0
    translation: str = ""
    full_sequence: str = ""
    organism: str = ""
    taxonomy_id: str = ""


@dataclass
class VerifiedPrimerPair:
    """A primer pair that has been verified against the CDS."""
    forward: str = ""
    reverse: str = ""
    reverse_comp: str = ""
    fwd_position: Optional[int] = None
    fwd_strand: str = ""
    rev_position: Optional[int] = None
    rev_strand: str = ""
    source_pmcid: str = ""
    source_pmid: str = ""
    citation: str = ""
    title: str = ""
    doi: str = ""


@dataclass
class TranscriptEligibility:
    """Outcome of the human/mouse RefSeq mRNA scope check."""
    eligible: bool
    accession: str = ""
    organism: str = ""
    expected_taxonomy_id: str = ""
    taxonomy_id: str = ""
    reasons: list[str] = field(default_factory=list)

    @property
    def message(self) -> str:
        if self.eligible:
            return f"{self.accession} is a {self.organism} RefSeq mRNA with an annotated CDS."
        label = self.accession or "This record"
        return (
            f"{label} can't be used: " + " ".join(self.reasons) + " "
            "The Primer Finder accepts only curated RefSeq mRNA records (NM_) "
            "with an annotated coding sequence for the selected organism."
        )


# ── Organism scope ────────────────────────────────────────────────────


def normalize_organism(organism: str) -> str:
    """Map user-facing organism names to the canonical scientific name."""
    value = (organism or "").strip().lower()
    if value in ("human", "homo sapiens"):
        return "Homo sapiens"
    if value in ("mouse", "mus musculus"):
        return "Mus musculus"
    raise ValueError(
        f"Unsupported organism {organism!r}. Choose Homo sapiens or Mus musculus."
    )


def organism_taxonomy_id(organism: str) -> str:
    return ORGANISM_TAXIDS[normalize_organism(organism)]


def nucleotide_scope_filter(organism: str) -> str:
    """Entrez terms that restrict Nucleotide results to curated RefSeq mRNA."""
    taxid = organism_taxonomy_id(organism)
    return (
        f"txid{taxid}[Organism:noexp] AND biomol_mrna[PROP] "
        f"AND srcdb_refseq_known[PROP]"
    )


def build_scoped_query(user_query: str, organism: str) -> str:
    """Wrap a (possibly user-edited) query with the server-side scope filter.

    The scope is always appended here, on the server, so editing the visible
    query string cannot widen results beyond the selected organism.
    """
    user_query = (user_query or "").strip()
    if not user_query:
        raise ValueError("The refined query is empty.")
    return f"({user_query}) AND {nucleotide_scope_filter(organism)}"


def record_taxonomy_id(record: SeqIO.SeqRecord) -> str:
    """Return the NCBI taxonomy ID from the record's ``source`` feature."""
    for feat in record.features:
        if feat.type != "source":
            continue
        for xref in feat.qualifiers.get("db_xref", []):
            if xref.startswith("taxon:"):
                return xref.split(":", 1)[1].strip()
    return ""


def _record_accession(record: SeqIO.SeqRecord) -> str:
    """The versioned accession, e.g. NM_005269.3."""
    accessions = record.annotations.get("accessions") or []
    version = record.annotations.get("sequence_version")
    if record.id and record.id not in ("", "<unknown id>"):
        return record.id
    if accessions:
        return f"{accessions[0]}.{version}" if version else accessions[0]
    return record.name or ""


def _first_cds_feature(record: SeqIO.SeqRecord):
    for feat in record.features:
        if feat.type == "CDS" and feat.location is not None:
            if int(feat.location.end) > int(feat.location.start):
                return feat
    return None


def check_transcript_eligibility(
    record: SeqIO.SeqRecord, organism: str
) -> TranscriptEligibility:
    """Decide from the fetched record's own metadata whether it is in scope.

    Requires a curated RefSeq mRNA (``NM_`` accession, mRNA molecule type),
    an annotated CDS feature, and a ``taxon:`` cross-reference matching the
    selected organism (9606 human, 10090 mouse).
    """
    canonical = normalize_organism(organism)
    expected_taxid = ORGANISM_TAXIDS[canonical]
    accession = _record_accession(record)
    taxid = record_taxonomy_id(record)
    reasons: list[str] = []

    if not accession.upper().startswith(CURATED_MRNA_PREFIX):
        reasons.append("It is not a curated RefSeq mRNA (accession does not start with NM_).")
    else:
        molecule = str(record.annotations.get("molecule_type", "")).lower()
        if molecule and molecule != "mrna":
            reasons.append(f"Its molecule type is {molecule}, not mRNA.")

    if _first_cds_feature(record) is None:
        reasons.append("It has no annotated coding sequence (CDS).")

    if not taxid:
        reasons.append("It has no NCBI taxonomy ID, so its organism can't be confirmed.")
    elif taxid != expected_taxid:
        found = next((name for name, tid in ORGANISM_TAXIDS.items() if tid == taxid), "")
        found_label = f"{found} (taxid {taxid})" if found else f"taxid {taxid}"
        reasons.append(
            f"It is from {found_label}, but {canonical} (taxid {expected_taxid}) is selected."
        )

    return TranscriptEligibility(
        eligible=not reasons,
        accession=accession,
        organism=canonical,
        expected_taxonomy_id=expected_taxid,
        taxonomy_id=taxid,
        reasons=reasons,
    )


def is_active_transcript_in_scope(cds: Optional[CDSResult], organism: str) -> bool:
    """Defensive check used before enabling primer matching and reports."""
    if cds is None:
        return False
    try:
        expected = organism_taxonomy_id(organism)
    except ValueError:
        return False
    return (
        cds.accession.upper().startswith(CURATED_MRNA_PREFIX)
        and cds.taxonomy_id == expected
        and bool(cds.cds_dna)
    )


# ── NCBI Nucleotide helpers ──────────────────────────────────────────


def parse_ncbi_url(url: str) -> Optional[str]:
    """Extract an accession or GI from an NCBI nuccore URL.

    Handles forms like:
      https://www.ncbi.nlm.nih.gov/nuccore/NM_005269.3
      https://www.ncbi.nlm.nih.gov/nuccore/12345678
    """
    m = re.match(
        r"^https?://(?:www\.)?ncbi\.nlm\.nih\.gov/nuccore/([A-Za-z0-9_.]+)",
        (url or "").strip(),
    )
    return m.group(1) if m else None


def _summaries_to_results(
    summaries: Any, organism: str, gene: str = ""
) -> list[dict]:
    """Turn esummary records into scored result dicts within scope."""
    taxid = organism_taxonomy_id(organism)
    gene_upper = gene.upper()
    results = []
    for s in summaries:
        acc = str(s.get("AccessionVersion", s.get("Caption", "")))
        if not acc.upper().startswith(CURATED_MRNA_PREFIX):
            continue
        raw_taxid = s.get("TaxId")
        try:
            # Biopython returns IntegerElement here; its str() is not the number.
            summary_taxid = str(int(raw_taxid)) if raw_taxid not in (None, "") else ""
        except (TypeError, ValueError):
            summary_taxid = ""
        if summary_taxid and summary_taxid != taxid:
            continue
        title = str(s.get("Title", ""))
        length = int(s.get("Length", 0))

        title_upper = title.upper()
        score = 0
        if gene_upper and gene_upper in title_upper:
            score += 10
        if "MRNA" in title_upper:
            score += 5
        if "TRANSCRIPT VARIANT 1" in title_upper:
            score += 8
        elif "TRANSCRIPT VARIANT" in title_upper:
            score += 2

        results.append({
            "id": str(s["Id"]),
            "title": title,
            "accession": acc,
            "length": length,
            "link": f"https://www.ncbi.nlm.nih.gov/nuccore/{acc}",
            "score": score,
        })
    if gene_upper:
        results.sort(key=lambda r: r["score"], reverse=True)
    return results


def initial_nucleotide_query(gene: str, organism: str) -> str:
    """The user-visible starting query for a gene search (scope added server-side)."""
    return f'("{gene.strip()}"[Title]) AND mRNA[Title]'


def search_nucleotide(
    gene: str,
    organism: str = "Homo sapiens",
    retmax: int = 100,
    **credentials: str | None,
) -> list[dict]:
    """Search NCBI Nucleotide for curated RefSeq mRNA of *gene* in *organism*.

    Returns a list of dicts with: id, title, accession, length, link, score,
    sorted so "transcript variant 1, mRNA" records appear first.
    """
    gene = gene.strip()
    creds = _credentials(credentials)
    query_variants = [
        initial_nucleotide_query(gene, organism),
        f'("{gene}"[Title])',
        f'("{gene}"[Gene Name])',
    ]

    ids: list[str] = []
    seen_ids: set[str] = set()
    for query in query_variants:
        record = NCBI_CLIENT.esearch(
            creds, db="nucleotide", term=build_scoped_query(query, organism), retmax=retmax
        )
        for found_id in record.get("IdList", []):
            if found_id not in seen_ids:
                seen_ids.add(found_id)
                ids.append(found_id)
        if ids:
            break

    if not ids:
        return []

    summaries = NCBI_CLIENT.esummary(
        creds, db="nucleotide", id=",".join(ids[:retmax]), retmax=retmax
    )
    return _summaries_to_results(summaries, organism, gene)


def run_refined_nucleotide_search(
    user_query: str,
    organism: str,
    retmax: int = 100,
    **credentials: str | None,
) -> list[dict]:
    """Run a user-edited Nucleotide query with the organism scope enforced."""
    creds = _credentials(credentials)
    record = NCBI_CLIENT.esearch(
        creds, db="nucleotide", term=build_scoped_query(user_query, organism), retmax=retmax
    )
    ids = record.get("IdList", [])
    if not ids:
        return []
    summaries = NCBI_CLIENT.esummary(creds, db="nucleotide", id=",".join(ids), retmax=retmax)
    return _summaries_to_results(summaries, organism)


def _pick_best_record(results: list[dict], gene: str) -> Optional[dict]:
    """Heuristically pick the best "transcript variant 1, mRNA" record."""
    gene_upper = gene.upper()
    scored: list[tuple[int, dict]] = []
    for r in results:
        title = r["title"].upper()
        score = 0
        if gene_upper in title:
            score += 10
        else:
            continue
        if "MRNA" in title:
            score += 5
        if "TRANSCRIPT VARIANT 1" in title:
            score += 8
        elif "TRANSCRIPT VARIANT" in title:
            score += 2
        if "PREDICTED" in title:
            score -= 6
        scored.append((score, r))
    if not scored:
        return results[0] if results else None
    scored.sort(key=lambda x: x[0], reverse=True)
    return scored[0][1]


def fetch_genbank_record(accession_or_id: str, **credentials: str | None) -> SeqIO.SeqRecord:
    """Download and parse a single GenBank flat-file record."""
    return NCBI_CLIENT.efetch_genbank(
        _credentials(credentials), db="nucleotide", id=accession_or_id
    )


def extract_cds(record: SeqIO.SeqRecord) -> CDSResult:
    """Pull the first CDS feature from a SeqRecord."""
    cds_feature = _first_cds_feature(record)
    if cds_feature is None:
        raise ValueError("No CDS feature found in this GenBank record.")

    start = int(cds_feature.location.start)
    end = int(cds_feature.location.end)
    cds_dna = str(record.seq[start:end])
    translation = cds_feature.qualifiers.get("translation", [""])[0]

    return CDSResult(
        accession=_record_accession(record),
        description=record.description,
        cds_dna=cds_dna,
        cds_start=start + 1,
        cds_end=end,
        translation=translation,
        full_sequence=str(record.seq),
        organism=str(record.annotations.get("organism", "")),
        taxonomy_id=record_taxonomy_id(record),
    )


def load_eligible_transcript(
    record: SeqIO.SeqRecord, organism: str
) -> CDSResult:
    """Check scope on an already fetched record, then extract its CDS.

    Raises :class:`IneligibleTranscriptError` when the record is out of scope.
    """
    eligibility = check_transcript_eligibility(record, organism)
    if not eligibility.eligible:
        raise IneligibleTranscriptError(eligibility)
    return extract_cds(record)


def fetch_eligible_transcript(
    accession_or_id: str, organism: str, **credentials: str | None
) -> CDSResult:
    """Fetch a record and return its CDS only if it is in scope."""
    record = fetch_genbank_record(accession_or_id, **credentials)
    return load_eligible_transcript(record, organism)


def lookup_gene(
    gene: str,
    organism: str = "Homo sapiens",
    **credentials: str | None,
) -> tuple[list[dict], Optional[CDSResult]]:
    """High-level: search → pick best → fetch → check scope → extract CDS."""
    summaries = search_nucleotide(gene, organism, **credentials)
    if not summaries:
        return summaries, None
    best = _pick_best_record(summaries, gene)
    if best is None:
        return summaries, None
    return summaries, fetch_eligible_transcript(best["id"], organism, **credentials)


def fetch_cds_by_accession(
    accession: str, organism: str, **credentials: str | None
) -> CDSResult:
    """Fetch a GenBank record by accession and extract its in-scope CDS."""
    return fetch_eligible_transcript(accession, organism, **credentials)


# ═════════════════════════════════════════════════════════════════════
# PMC FULL-TEXT PRIMER SEARCH
# ═════════════════════════════════════════════════════════════════════


def configured_pmc_article_budget(default: int = DEFAULT_PMC_ARTICLE_BUDGET) -> int:
    """Article budget per PMC search, from ``PMC_ARTICLE_BUDGET`` if set."""
    raw = os.environ.get("PMC_ARTICLE_BUDGET", "").strip()
    if not raw:
        return default
    try:
        value = int(raw)
    except ValueError:
        return default
    return value if value > 0 else default


class ArticleBudget:
    """Unique-article budget shared by one PMC search and all its fallbacks."""

    def __init__(self, limit: int):
        self.limit = max(0, int(limit))
        self._claimed: list[str] = []
        self._seen: set[str] = set()

    @property
    def used(self) -> int:
        return len(self._claimed)

    @property
    def remaining(self) -> int:
        return max(0, self.limit - self.used)

    @property
    def exhausted(self) -> bool:
        return self.remaining == 0

    def claim(self, ids: list[str]) -> list[str]:
        """Deduplicate *ids* against earlier claims and take what fits."""
        granted: list[str] = []
        for article_id in ids:
            if self.remaining == 0:
                break
            article_id = str(article_id).strip()
            if not article_id or article_id in self._seen:
                continue
            self._seen.add(article_id)
            self._claimed.append(article_id)
            granted.append(article_id)
        return granted


@dataclass
class PMCSearchResult:
    """Articles and verified pairs from one **Search PMC for Primers** action."""
    articles: list[dict] = field(default_factory=list)
    verified_pairs: list[VerifiedPrimerPair] = field(default_factory=list)
    budget: int = DEFAULT_PMC_ARTICLE_BUDGET
    articles_fetched: int = 0
    budget_exhausted: bool = False
    partial: bool = False
    throttled: bool = False
    failed_fetches: int = 0
    stages_run: list[str] = field(default_factory=list)
    notice: str = ""


def _pmc_queries(gene: str, organism: str) -> list[tuple[str, list[str]]]:
    """Focused query family first, then the broader gene-mention fallback.

    Within each family the second query only runs if the first finds nothing
    new, matching the previous behavior.
    """
    org = "human" if normalize_organism(organism) == "Homo sapiens" else "mouse"
    return [
        ("focused", [
            f'"{gene}" AND (primer OR "PCR" OR "RT-PCR" OR "qPCR" OR "real-time PCR")'
            f' AND ("{org}") AND open access[filter]',
            f'"{gene}" AND (primer OR "PCR" OR "RT-PCR" OR "qPCR") AND ("{org}")',
        ]),
        ("broad", [
            f'"{gene}" AND open access[filter]',
            f'"{gene}"',
        ]),
    ]


def search_pmc_for_primer_pairs(
    gene: str,
    organism: str,
    cds_sequence: str,
    budget: Optional[int] = None,
    on_article: Optional[Callable[[int, int, dict], None]] = None,
    **credentials: str | None,
) -> PMCSearchResult:
    """Search PMC and verify primer pairs under one shared article budget.

    The focused search and both fallbacks draw from the same budget of unique
    articles (default 20). IDs are deduplicated before any article is fetched.
    The broader fallback only runs if the focused search found no verified
    pair. If NCBI throttles a request, the search stops and returns what it
    has, marked as partial.
    """
    creds = _credentials(credentials)
    limit = budget if budget is not None else configured_pmc_article_budget()
    tracker = ArticleBudget(limit)
    result = PMCSearchResult(budget=tracker.limit)
    processed = 0

    try:
        for stage, queries in _pmc_queries(gene, organism):
            if tracker.exhausted:
                break
            if stage == "broad" and result.verified_pairs:
                break
            for query in queries:
                if tracker.exhausted:
                    break
                # Ask for enough IDs to fill the remaining budget after dedup.
                record = NCBI_CLIENT.esearch(
                    creds,
                    db="pmc",
                    term=query,
                    retmax=tracker.remaining + tracker.used,
                    sort="relevance",
                )
                result.stages_run.append(stage)
                new_ids = tracker.claim(list(record.get("IdList", [])))
                if not new_ids:
                    continue
                for pmc_id in new_ids:
                    processed += 1
                    article = _fetch_pmc_summary(pmc_id, **creds)
                    if article is None:
                        result.failed_fetches += 1
                        continue
                    result.articles.append(article)
                    result.articles_fetched += 1
                    if on_article:
                        on_article(processed, tracker.limit, article)
                    try:
                        result.verified_pairs.extend(
                            extract_and_verify_primers(article, gene, cds_sequence, **creds)
                        )
                    except Exception:
                        continue
                # A family's second query only runs when the first found nothing new.
                break
    except NCBIRateLimitError:
        result.throttled = True
        result.partial = True
        result.notice = (
            "NCBI throttled the PMC search (HTTP 429). "
            + ("These results are partial. " if result.articles else "")
            + "Wait a few seconds, then try Search PMC for Primers again."
        )
    except NCBIRequestError as exc:
        result.partial = True
        result.notice = (
            f"{exc} "
            + ("These results are partial. " if result.articles else "")
            + "Try Search PMC for Primers again."
        )

    if result.failed_fetches and not result.partial:
        result.partial = True
        result.notice = (
            f"{result.failed_fetches} article(s) could not be retrieved, "
            "so these results are partial."
        )
    result.budget_exhausted = tracker.exhausted
    return result


def search_pmc_for_primers(
    gene: str,
    organism: str = "human",
    retmax: int = DEFAULT_PMC_ARTICLE_BUDGET,
    **credentials: str | None,
) -> list[dict]:
    """Return metadata for PMC articles likely to contain primers for *gene*.

    Kept for compatibility. The app uses :func:`search_pmc_for_primer_pairs`,
    which shares one article budget across the focused search and fallbacks.
    """
    creds = _credentials(credentials)
    tracker = ArticleBudget(retmax)
    for query in _pmc_queries(gene, organism)[0][1]:
        record = NCBI_CLIENT.esearch(creds, db="pmc", term=query, retmax=retmax, sort="relevance")
        ids = tracker.claim(list(record.get("IdList", [])))
        if ids:
            return [a for a in (_fetch_pmc_summary(i, **creds) for i in ids) if a]
    return []


def _fetch_pmc_summary(pmc_id: str, **credentials: str | None) -> Optional[dict]:
    """Fetch metadata for a single PMC article using efetch XML.

    NCBI errors (including throttling) propagate so callers can stop and
    report partial results. Parsing problems return ``None``.
    """
    raw = NCBI_CLIENT.efetch_text(
        _credentials(credentials), db="pmc", id=pmc_id, rettype="xml"
    )
    try:
        return _parse_pmc_article(pmc_id, raw)
    except Exception:
        return None


def _parse_pmc_article(pmc_id: str, raw: str) -> dict:
    # Extract metadata from XML with regex (lightweight, no lxml needed)
    title = _xml_extract(raw, "article-title") or "Unknown Title"
    pmid = _xml_extract(raw, "article-id", attr_filter='pub-id-type="pmid"') or ""
    pmcid = f"PMC{pmc_id}"
    doi = _xml_extract(raw, "article-id", attr_filter='pub-id-type="doi"') or ""

    # Authors
    author_matches = re.findall(
        r"<surname>([^<]+)</surname>\s*<given-names>([^<]+)</given-names>",
        raw,
    )
    authors = ", ".join(f"{sn} {gn[0]}" for sn, gn in author_matches[:6]) if author_matches else ""
    if len(author_matches) > 6:
        authors += " et al."

    # Journal info
    journal = _xml_extract(raw, "journal-title") or _xml_extract(raw, "abbrev-journal-title") or ""
    year = _xml_extract(raw, "year") or ""
    volume = _xml_extract(raw, "volume") or ""
    issue = _xml_extract(raw, "issue") or ""
    fpage = _xml_extract(raw, "fpage") or ""
    lpage = _xml_extract(raw, "lpage") or ""
    pages = f"{fpage}-{lpage}" if fpage and lpage else fpage

    # Build citation
    cite_parts = []
    if authors:
        cite_parts.append(f"{authors}.")
    if title:
        cite_parts.append(title)
    journal_part = journal
    if year:
        journal_part += f" {year}"
    if volume:
        journal_part += f";{volume}"
    if issue:
        journal_part += f"({issue})"
    if pages:
        journal_part += f":{pages}."
    else:
        journal_part += "."
    cite_parts.append(journal_part)
    if doi:
        cite_parts.append(f"doi: {doi};")
    cite_parts.append(f"PMCID: {pmcid}")

    citation = " ".join(cite_parts)

    return {
        "pmc_id": pmc_id,
        "pmcid": pmcid,
        "pmid": pmid,
        "title": title,
        "citation": citation,
        "doi": doi,
        "authors": authors,
        "raw_xml": raw,  # keep for full-text primer extraction
    }


def _xml_extract(xml: str, tag: str, attr_filter: str = "") -> Optional[str]:
    """Quick-and-dirty single-value XML tag extractor."""
    if attr_filter:
        pattern = rf"<{tag}\s+{attr_filter}[^>]*>([^<]+)</{tag}>"
    else:
        pattern = rf"<{tag}[^>]*>([^<]+)</{tag}>"
    m = re.search(pattern, xml)
    return m.group(1).strip() if m else None


def fetch_pmc_fulltext(
    pmc_id: str,
    raw_xml: str = "",
    **credentials: str | None,
) -> str:
    """
    Get stripped plain text from a PMC article.

    If *raw_xml* is already available (from the search step), reuses it.
    Otherwise fetches from NCBI.
    """
    if not raw_xml:
        try:
            raw_xml = NCBI_CLIENT.efetch_text(
                _credentials(credentials), db="pmc", id=pmc_id.replace("PMC", ""), rettype="xml"
            )
        except NCBIRateLimitError:
            raise
        except Exception:
            return ""

    # Strip XML tags → plain text
    text = re.sub(r"<[^>]+>", " ", raw_xml)
    text = re.sub(r"\s+", " ", text)
    return text


def extract_and_verify_primers(
    article: dict,
    gene: str,
    cds_sequence: str,
    **credentials: str | None,
) -> list[VerifiedPrimerPair]:
    """
    The core upgrade: extract primers from a PMC full-text article,
    assign directions, and programmatically verify them against the CDS.

    Steps:
      1. Get full text from the article's raw_xml.
      2. Run direction-aware regex extraction.
      3. For each candidate pair (forward + reverse), verify against CDS.
      4. Return only verified pairs.
    """
    raw_xml = article.get("raw_xml", "")
    pmc_id = article.get("pmc_id", "")
    full_text = fetch_pmc_fulltext(pmc_id, raw_xml, **credentials)

    if not full_text:
        return []

    # ── Extract primers with direction labels ─────────────────────────
    candidates = extract_primers_with_direction(full_text)

    if not candidates:
        return []

    # ── Separate into forward / reverse / unknown ─────────────────────
    forwards = [c for c in candidates if c.direction == "forward"]
    reverses = [c for c in candidates if c.direction == "reverse"]
    unknowns = [c for c in candidates if c.direction == ""]

    # ── Try to match unknown primers by CDS strand mapping ────────────
    # Forward primers typically match the sense strand;
    # Reverse primers typically match the antisense strand.
    for unk in unknowns:
        pos_sense = find_primer_on_either_strand(unk.sequence, cds_sequence)
        if pos_sense[1] == "sense":
            forwards.append(unk)
        elif pos_sense[1] == "antisense":
            reverses.append(unk)

    # ── Check all possible fwd × rev combinations ────────────────────
    verified_pairs: list[VerifiedPrimerPair] = []

    for fwd_candidate in forwards:
        for rev_candidate in reverses:
            result = verify_primer_pair(fwd_candidate.sequence, rev_candidate.sequence, cds_sequence)
            if result["both_map"]:
                pair = VerifiedPrimerPair(
                    forward=result["forward_seq"],
                    reverse=result["reverse_seq"],
                    reverse_comp=result["reverse_complement"],
                    fwd_position=result["fwd_sense_pos"],
                    fwd_strand="sense",
                    rev_position=result["reverse_antisense_binding_pos"],
                    rev_strand="antisense",
                    source_pmcid=article.get("pmcid", ""),
                    source_pmid=article.get("pmid", ""),
                    citation=article.get("citation", ""),
                    title=article.get("title", ""),
                    doi=article.get("doi", ""),
                )
                verified_pairs.append(pair)

    # If we had no labelled fwd/rev but have ≥2 unknowns that map,
    # try pairing them by strand (sense = fwd, antisense = rev)
    if not verified_pairs and len(unknowns) >= 2:
        sense_hits = []
        antisense_hits = []
        for unk in unknowns:
            pos, strand = find_primer_on_either_strand(unk.sequence, cds_sequence)
            if strand == "sense":
                sense_hits.append((unk, pos))
            elif strand == "antisense":
                antisense_hits.append((unk, pos))
        for fwd_unk, fwd_pos in sense_hits:
            for rev_unk, rev_pos in antisense_hits:
                result = verify_primer_pair(fwd_unk.sequence, rev_unk.sequence, cds_sequence)
                if result["both_map"]:
                    pair = VerifiedPrimerPair(
                        forward=result["forward_seq"],
                        reverse=result["reverse_seq"],
                        reverse_comp=result["reverse_complement"],
                        fwd_position=result["fwd_sense_pos"],
                        fwd_strand="sense",
                        rev_position=result["reverse_antisense_binding_pos"],
                        rev_strand="antisense",
                        source_pmcid=article.get("pmcid", ""),
                        source_pmid=article.get("pmid", ""),
                        citation=article.get("citation", ""),
                        title=article.get("title", ""),
                        doi=article.get("doi", ""),
                    )
                    verified_pairs.append(pair)

    return verified_pairs


# ── Legacy PubMed search (fallback) ──────────────────────────────────


def search_pubmed_for_primers(
    gene: str,
    organism: str = "human",
    retmax: int = 15,
    **credentials: str | None,
) -> list[dict]:
    """Fallback PubMed abstract search."""
    query = f'("{gene}" AND (primer OR "PCR" OR "RT-PCR") AND ("{organism}"))'
    creds = _credentials(credentials)
    record = NCBI_CLIENT.esearch(creds, db="pubmed", term=query, retmax=retmax, sort="relevance")

    ids = record.get("IdList", [])
    if not ids:
        return []

    records = NCBI_CLIENT.efetch_parsed(creds, db="pubmed", id=",".join(ids), rettype="xml")

    articles: list[dict] = []
    for article in records.get("PubmedArticle", []):
        medline = article.get("MedlineCitation", {})
        pmid = str(medline.get("PMID", ""))
        art = medline.get("Article", {})
        title = art.get("ArticleTitle", "")

        journal = art.get("Journal", {})
        journal_title = journal.get("ISOAbbreviation", journal.get("Title", ""))
        pub_date = journal.get("JournalIssue", {}).get("PubDate", {})
        year = pub_date.get("Year", "")
        volume = journal.get("JournalIssue", {}).get("Volume", "")
        issue = journal.get("JournalIssue", {}).get("Issue", "")
        pages = art.get("Pagination", {}).get("MedlinePgn", "")

        author_list = art.get("AuthorList", [])
        authors_str = ""
        if author_list:
            names = []
            for a in author_list:
                ln = a.get("LastName", "")
                ini = a.get("Initials", "")
                if ln:
                    names.append(f"{ln} {ini}".strip())
            authors_str = ", ".join(names)

        abstract_parts = art.get("Abstract", {}).get("AbstractText", [])
        abstract = " ".join(str(p) for p in abstract_parts)

        doi = ""
        pmcid = ""
        id_list = article.get("PubmedData", {}).get("ArticleIdList", [])
        for aid in id_list:
            attrs = aid.attributes if hasattr(aid, "attributes") else {}
            if attrs.get("IdType") == "doi":
                doi = str(aid)
            elif attrs.get("IdType") == "pmc":
                pmcid = str(aid)

        citation_parts = []
        if authors_str:
            citation_parts.append(authors_str + ".")
        if title:
            citation_parts.append(title)
        journal_part = journal_title
        if year:
            journal_part += f" {year}"
        if volume:
            journal_part += f";{volume}"
        if issue:
            journal_part += f"({issue})"
        if pages:
            journal_part += f":{pages}"
        journal_part += "."
        citation_parts.append(journal_part)
        if doi:
            citation_parts.append(f"doi: {doi};")
        if pmcid:
            citation_parts.append(f"PMCID: {pmcid}")
        citation = " ".join(citation_parts)

        articles.append({
            "pmid": pmid,
            "pmcid": pmcid,
            "title": title,
            "abstract": abstract,
            "citation": citation,
            "doi": doi,
            "authors": authors_str,
        })

    return articles
