"""
Gene Primer Lookup Tool – Streamlit Application (v3)
=====================================================

Features:
  - Tabbed UI: Main Workflow | Filter DNA | Sequence Calculator
  - Input: gene name or direct NCBI nuccore URL, limited to curated
    human (taxid 9606) or mouse (taxid 10090) RefSeq mRNA (NM_) records
    with an annotated CDS
  - Variant selection from multiple NCBI results
  - Clickable DOI/PMCID reference links
  - Built-in Filter DNA utility (strips non-DNA characters)
  - Built-in Sequence Calculator (Reverse / Complement / RC)

Run with:
    python3 -m streamlit run app.py
"""

from __future__ import annotations

import os
import re
import textwrap
from html import escape as html_escape
import streamlit as st

from utils import (
    build_report_docx,
    build_report_pdf,
    filter_dna,
    reverse_complement,
    complement_only,
    reverse_only,
    find_primer_in_sequence,
    format_origin_block,
    format_filtered_dna,
    find_primer_on_either_strand,
    extract_primers_from_text,
    extract_primers_with_direction,
    verify_primer_pair,
)
from ncbi_queries import (
    NCBI_POLICIES_URL,
    CDSResult,
    IneligibleTranscriptError,
    NCBIRequestError,
    VerifiedPrimerPair,
    configured_pmc_article_budget,
    fetch_eligible_transcript,
    initial_nucleotide_query,
    is_active_transcript_in_scope,
    nucleotide_scope_filter,
    parse_ncbi_url,
    run_refined_nucleotide_search,
    search_nucleotide,
    search_pmc_for_primer_pairs,
    user_facing_error,
)

MATCH_LABEL = "Matches selected coding sequence"

# ── Page config ──────────────────────────────────────────────────────

st.set_page_config(
    page_title="Gene Primer Lookup",
    layout="wide",
)

# ── Styles ───────────────────────────────────────────────────────────
# Colors and fonts for Streamlit's own widgets live in .streamlit/config.toml.
# This block styles the app's own HTML to match: the transcript panel, the
# amplicon map, primer labels, the report and the utility results.

st.markdown("""
<style>
:root {
    --bench: #F2F4F1;
    --plate: #FFFFFF;
    --ink: #1B2A26;
    --graphite: #5C6B66;
    --rule: #D6DDD8;
    --rule-soft: #E6EBE7;
    --sybr: #0F7B55;
    --sybr-wash: #E3F1EA;
    --rox: #A8325E;
    --rox-wash: #F6E6EC;
    --slate: #2F5D7C;
    --amber-ink: #5E4108;
    --amber-wash: #F8EED9;
    --error: #B42318;
    --error-wash: #FBE9E7;
    --mono: 'IBM Plex Mono', ui-monospace, SFMono-Regular, Menlo, monospace;
}

[data-testid="stMainBlockContainer"] { max-width: 1060px; padding-top: 2.75rem; padding-bottom: 5rem; }

/* Header */
.app-head { display: flex; align-items: center; gap: 1rem; margin: 0 0 1.5rem; }
.app-mark { flex: none; width: 64px; height: 30px; }
.app-title { font-size: 1.75rem; font-weight: 600; letter-spacing: -0.02em; line-height: 1.15; color: var(--ink); }
.app-lede { color: var(--graphite); font-size: 1rem; line-height: 1.5; margin: 0.2rem 0 0; max-width: 64ch; }

/* Tabs */
.stTabs [data-baseweb="tab-list"] { gap: 1.75rem; border-bottom: 1px solid var(--rule); }
.stTabs [data-baseweb="tab"] { padding: 0.55rem 0 0.7rem; font-size: 0.95rem; color: var(--graphite); }
.stTabs [data-baseweb="tab"][aria-selected="true"] { font-weight: 600; }
.stTabs [data-baseweb="tab-border"] { display: none; }
.stTabs [data-baseweb="tab-panel"] { padding-top: 1.5rem; }

/* Workflow steps: a real sequence, so they are numbered */
.step { display: flex; align-items: baseline; gap: 0.7rem; margin: 2.25rem 0 0.25rem;
        padding-top: 1.6rem; border-top: 1px solid var(--rule); }
.step.first { margin-top: 0; padding-top: 0; border-top: 0; }
.step-num { font-size: 1.25rem; font-weight: 600; color: var(--sybr); font-variant-numeric: tabular-nums; }
.step-title { font-size: 1.25rem; font-weight: 600; color: var(--ink); letter-spacing: -0.01em; }
.step-lede { color: var(--graphite); font-size: 0.95rem; line-height: 1.55; margin: 0 0 0.9rem; max-width: 72ch; }
.tool-title { font-size: 1.25rem; font-weight: 600; color: var(--ink); letter-spacing: -0.01em; margin-bottom: 0.2rem; }
.muted { color: var(--graphite); font-size: 0.9rem; }
.empty { color: var(--graphite); font-size: 0.95rem; padding: 1.5rem 0; }

/* Status pills */
.status-pill { display: inline-flex; align-items: center; gap: 0.45rem; padding: 0.18rem 0.65rem;
               border-radius: 999px; font-size: 0.8rem; font-weight: 500; line-height: 1.45; }
.status-pill::before { content: ""; width: 0.42rem; height: 0.42rem; border-radius: 50%; background: currentColor; flex: none; }
.status-success { background: var(--sybr-wash); color: #0B5E41; }
.status-warning { background: var(--amber-wash); color: var(--amber-ink); }
.status-error   { background: var(--error-wash); color: var(--error); }
.pill-row { display: flex; align-items: center; gap: 0.6rem; flex-wrap: wrap; margin: 0.25rem 0 0.75rem; }
.pill-row code { font-family: var(--mono); font-size: 0.82rem; background: none; color: var(--graphite); padding: 0; }

/* Search results */
.result-count { color: var(--graphite); font-size: 0.9rem; margin: 0.75rem 0 0.5rem; }
.table-wrap { background: var(--plate); border: 1px solid var(--rule); border-radius: 10px; overflow-x: auto; margin-bottom: 1rem; }
.variant-table { width: 100%; border-collapse: collapse; font-size: 0.875rem; }
.variant-table th { text-align: left; font-weight: 500; color: var(--graphite); padding: 0.6rem 0.9rem;
                    border-bottom: 1px solid var(--rule); background: #F7F9F7; white-space: nowrap; }
.variant-table th, .variant-table td { border: 0; }
.variant-table td { padding: 0.55rem 0.9rem; border-bottom: 1px solid var(--rule-soft); color: var(--ink); vertical-align: top; }
.variant-table tr:last-child td { border-bottom: 0; }
.variant-table tbody tr:hover td { background: #F7F9F7; }
.variant-table .idx { color: var(--graphite); width: 2.5rem; font-variant-numeric: tabular-nums; }
.variant-table .num { text-align: right; font-variant-numeric: tabular-nums; white-space: nowrap; }
.variant-table code { font-family: var(--mono); font-size: 0.82rem; background: none; color: var(--ink); padding: 0; white-space: nowrap; }
.variant-table a { color: var(--sybr); white-space: nowrap; }

/* Selected transcript */
.transcript { background: var(--plate); border: 1px solid var(--rule); border-left: 3px solid var(--sybr);
              border-radius: 10px; padding: 1.05rem 1.3rem 1.1rem; margin: 0.25rem 0 0.75rem; }
.tx-top { display: flex; align-items: baseline; gap: 0.75rem; flex-wrap: wrap; }
.tx-acc { font-family: var(--mono); font-weight: 500; font-size: 1.05rem; color: var(--ink); }
.tx-link { margin-left: auto; font-size: 0.875rem; }
.tx-desc { color: var(--ink); margin: 0.2rem 0 1rem; font-size: 0.95rem; line-height: 1.45; }
.tx-facts { display: grid; grid-template-columns: repeat(auto-fit, minmax(140px, 1fr)); gap: 0.75rem 1.5rem; margin: 0; }
.tx-facts dt { color: var(--graphite); font-size: 0.8rem; font-weight: 400; }
.tx-sub { display: block; font-size: 0.8rem; font-weight: 400; color: var(--graphite); }
.tx-facts dd { margin: 0.1rem 0 0; font-size: 1.05rem; font-weight: 500; font-variant-numeric: tabular-nums; color: var(--ink); }

/* Primer labels sit above copyable code blocks */
.primer-label { font-size: 0.875rem; color: var(--graphite); margin: 0.6rem 0 0.35rem; }
.primer-name { display: flex; align-items: center; gap: 0.5rem; }
.primer-name strong { color: var(--ink); font-weight: 600; }
.primer-sub { margin-top: 0.3rem; min-height: 1.55rem; display: flex; align-items: center; }
.st-key-primer-inputs input { font-family: var(--mono); font-size: 0.875rem; letter-spacing: 0.02em; }
.swatch { width: 0.65rem; height: 0.65rem; border-radius: 2px; flex: none; }
.swatch-fwd { background: var(--sybr); }
.swatch-rev { background: var(--rox); }
.swatch-rc  { border: 1.5px solid var(--rox); }

/* Amplicon map: where the pair lands on the coding sequence */
.amp-map { background: var(--plate); border: 1px solid var(--rule); border-radius: 10px; padding: 1.1rem 1.4rem 0.9rem; margin: 1rem 0 0.75rem; }
.amp-head { display: flex; align-items: baseline; gap: 0.6rem; flex-wrap: wrap; margin-bottom: 1.4rem; }
.amp-size { font-size: 1.6rem; font-weight: 600; letter-spacing: -0.02em; color: var(--ink); font-variant-numeric: tabular-nums; }
.amp-caption { color: var(--graphite); font-size: 0.9rem; }
.amp-track { position: relative; height: 2.6rem; margin: 0 0.25rem; }
.amp-cds { position: absolute; left: 0; right: 0; top: calc(60% - 1px); height: 2px; background: #B9C4BD; border-radius: 1px; }
.amp-span { position: absolute; top: calc(60% - 6px); height: 12px; background: var(--sybr-wash);
            transform-origin: left center; animation: amp-grow 0.7s cubic-bezier(0.2, 0.7, 0.2, 1) 0.1s both; }
.amp-primer { position: absolute; top: calc(60% - 7px); height: 14px; min-width: 14px; }
.amp-fwd { background: var(--sybr); clip-path: polygon(0 0, calc(100% - 7px) 0, 100% 50%, calc(100% - 7px) 100%, 0 100%); }
.amp-rev { background: var(--rox); clip-path: polygon(7px 0, 100% 0, 100% 100%, 7px 100%, 0 50%); transform: translateX(-100%); }
.amp-tag { position: absolute; top: 0; font-size: 0.75rem; font-weight: 600; line-height: 1; }
.amp-tag.fwd { color: var(--sybr); }
.amp-tag.rev { color: var(--rox); transform: translateX(-100%); }
.amp-scale { display: flex; justify-content: space-between; color: var(--graphite); font-size: 0.75rem;
             font-variant-numeric: tabular-nums; margin: 0.35rem 0.25rem 0; }
@keyframes amp-grow { from { transform: scaleX(0); } to { transform: scaleX(1); } }
@media (prefers-reduced-motion: reduce) { .amp-span { animation: none; } }

.ref { font-size: 0.875rem; color: var(--graphite); line-height: 1.5; margin: 0.9rem 0 0.25rem; max-width: 80ch; }
.ref-text { color: var(--ink); }
.ref-links { display: flex; gap: 1rem; margin-top: 0.3rem; }
.ref-links a { color: var(--sybr); }

.check-note { background: var(--amber-wash); color: var(--amber-ink); border-radius: 8px;
              padding: 0.65rem 0.9rem; font-size: 0.875rem; line-height: 1.5; margin: 0.5rem 0 0.5rem; }

/* Report preview */
.report-box { background: var(--plate); border: 1px solid var(--rule); border-radius: 10px; padding: 1.5rem 1.75rem;
              font-family: var(--mono); font-size: 0.78rem; line-height: 1.7; color: var(--ink);
              max-height: 36rem; overflow: auto; white-space: normal; overflow-wrap: anywhere; margin-top: 0.75rem; }
.report-box strong { color: var(--ink); font-weight: 500; }
.report-pre { white-space: pre-wrap; word-break: normal; overflow-wrap: anywhere; margin: 0.2rem 0 1rem; color: #3A4A45; }
.report-line { margin-bottom: 0.5rem; }
.report-reference { white-space: pre-wrap; overflow-wrap: anywhere; }
.report-highlight-fwd { background: var(--sybr-wash); color: #0B5E41; font-weight: 500; border-radius: 2px; }
.report-highlight-rc  { background: var(--rox-wash); color: var(--rox); font-weight: 500; border-radius: 2px; }

/* Utility results */
.util-result { background: var(--plate); border: 1px solid var(--rule); border-radius: 10px; padding: 0.85rem 1.1rem; margin: 0.6rem 0; }
.util-result-label { display: flex; align-items: center; gap: 0.5rem; font-size: 0.875rem; font-weight: 600; color: var(--ink); margin-bottom: 0.35rem; }
.util-result-label span { font-weight: 400; color: var(--graphite); }
.util-result-seq { font-family: var(--mono); font-size: 0.8125rem; line-height: 1.65; word-break: break-all;
                   white-space: pre-wrap; color: var(--ink); max-height: 18rem; overflow: auto; }
.comp { margin: 0.9rem 0 1.1rem; }
.comp-bar { display: flex; height: 8px; border-radius: 4px; overflow: hidden; background: var(--rule-soft); }
.comp-legend { display: flex; flex-wrap: wrap; gap: 0.4rem 1.4rem; margin-top: 0.6rem; font-size: 0.875rem;
               color: var(--graphite); font-variant-numeric: tabular-nums; }
.comp-legend b { color: var(--ink); font-weight: 600; margin-right: 0.15rem; }
.comp-key { display: inline-block; width: 0.6rem; height: 0.6rem; border-radius: 2px; margin-right: 0.4rem; }

/* Sidebar */
.side-title { font-size: 1rem; font-weight: 600; color: var(--ink); margin-bottom: 0.25rem; }
.side-steps { margin: 0.25rem 0 0; padding-left: 1.1rem; color: var(--graphite); font-size: 0.875rem; line-height: 1.5; }
.side-steps li { margin-bottom: 0.35rem; }
.sr-only { position: absolute; width: 1px; height: 1px; overflow: hidden; clip: rect(0 0 0 0); white-space: nowrap; }
</style>
""", unsafe_allow_html=True)

# ── Header ───────────────────────────────────────────────────────────

st.markdown(
    '<div class="app-head">'
    '<svg class="app-mark" viewBox="0 0 64 30" aria-hidden="true">'
    '<rect x="0" y="14" width="64" height="2" rx="1" fill="#B9C4BD"/>'
    '<rect x="14" y="10" width="36" height="10" fill="#E3F1EA"/>'
    '<path d="M6 8h12l6 7-6 7H6z" fill="#0F7B55"/>'
    '<path d="M58 8H46l-6 7 6 7h12z" fill="#A8325E"/>'
    "</svg>"
    "<div>"
    '<div class="app-title" role="heading" aria-level="1">Gene Primer Lookup</div>'
    '<p class="app-lede">Find published rt-qPCR primers for a human or mouse transcript, '
    "check them against its coding sequence, and download a report.</p>"
    "</div></div>",
    unsafe_allow_html=True,
)


def _get_server_ncbi_credentials() -> tuple[str, str]:
    """Resolve the email and key together from one server configuration."""
    if st.secrets.load_if_toml_exists():
        config = st.secrets.get("ncbi", {})
        configured_email = str(config.get("ncbi_email") or config.get("email") or "").strip()
        if configured_email:
            configured_key = str(config.get("ncbi_api_key") or config.get("api_key") or "").strip()
            return configured_email, configured_key

        configured_email = str(st.secrets.get("ncbi_email") or "").strip()
        if configured_email:
            configured_key = str(st.secrets.get("ncbi_api_key") or st.secrets.get("api_key") or "").strip()
            return configured_email, configured_key

    configured_email = os.environ.get("NCBI_EMAIL", "").strip()
    if configured_email:
        return configured_email, os.environ.get("NCBI_API_KEY", "").strip()

    return "", ""


# ── Sidebar config ───────────────────────────────────────────────────

ORGANISM_LABELS = {"Homo sapiens": "Human (Homo sapiens)", "Mus musculus": "Mouse (Mus musculus)"}

email, api_key = _get_server_ncbi_credentials()
with st.sidebar:
    st.markdown('<div class="side-title">Settings</div>', unsafe_allow_html=True)
    if not email:
        email = st.text_input(
            "Email for NCBI",
            placeholder="you@example.com",
            help="NCBI asks everyone who uses its E-utilities for a contact email.",
        )
        api_key = st.text_input(
            "NCBI API key (optional)",
            type="password",
            help="With a key, NCBI allows 10 requests per second instead of 3.",
        )
    organism = st.selectbox(
        "Organism",
        ["Homo sapiens", "Mus musculus"],
        index=0,
        format_func=ORGANISM_LABELS.get,
        help="Changing the organism clears the selected transcript and its results.",
    )

    st.markdown(
        '<div class="side-title" style="margin-top:1.5rem">How it works</div>'
        '<ol class="side-steps">'
        "<li>Search a gene symbol or paste an NCBI link.</li>"
        "<li>Pick a RefSeq mRNA (NM_) transcript.</li>"
        "<li>Search PubMed Central for published primers, or enter your own.</li>"
        "<li>Check the pair against the coding sequence and download the report.</li>"
        "</ol>",
        unsafe_allow_html=True,
    )
    st.caption(
        "This app uses NCBI E-utilities. See the "
        f"[NCBI policies and disclaimer]({NCBI_POLICIES_URL})."
    )

# ── Session state init ──────────────────────────────────────────────

# Everything derived from the selected transcript. Cleared whenever the
# organism or target changes, including when a new target is rejected.
TRANSCRIPT_STATE_DEFAULTS = {
    "cds": None,
    "selected_accession": "",
    "pmc_articles": [],
    "verified_pairs": [],
    "pmc_search_summary": None,
    "final_report": "",
    "final_report_html": "",
    "fwd_primer": "",
    "rev_primer": "",
    "reference": "",
    "auto_search_done": False,
}

# Everything derived from the current target (gene search or URL).
TARGET_STATE_DEFAULTS = {
    "gene": "",
    "input_type": "gene_name",
    "summaries": [],
    "last_ncbi_query": "",
}

for key, default in {
    **TRANSCRIPT_STATE_DEFAULTS,
    **TARGET_STATE_DEFAULTS,
    "variant_result_limit": 10,
    "active_organism": organism,
}.items():
    if key not in st.session_state:
        st.session_state[key] = default


def _reset_transcript_state() -> None:
    """Drop the selected transcript and every result derived from it."""
    for key, default in TRANSCRIPT_STATE_DEFAULTS.items():
        st.session_state[key] = default.copy() if isinstance(default, list) else default


def _reset_target_state() -> None:
    """Drop the current target, its search results and its transcript."""
    _reset_transcript_state()
    for key, default in TARGET_STATE_DEFAULTS.items():
        st.session_state[key] = default.copy() if isinstance(default, list) else default
    # Forget the edited refined query so it can't be re-run against a new target.
    st.session_state.pop("refined_query_input", None)


if st.session_state.active_organism != organism:
    _reset_target_state()
    st.session_state.active_organism = organism

# ── Helpers ──────────────────────────────────────────────────────────


def _require_ncbi_credentials() -> dict[str, str | None]:
    resolved_email = email.strip()
    if not resolved_email:
        st.error("Please enter your NCBI email in the sidebar or add it to Streamlit secrets.")
        st.stop()

    # Explicit None prevents Biopython from using its module-level API key.
    return {"email": resolved_email, "api_key": api_key.strip() or None}


def _show_ncbi_error(prefix: str, exc: BaseException) -> None:
    """Show an NCBI failure without exposing credentials."""
    st.error(f"{prefix}: {user_facing_error(exc, email, api_key)}")


def _detect_input_type(text: str) -> str:
    """Detect whether input is a URL, a pasted sequence, or a gene name."""
    text = text.strip()
    if re.match(r"https?://", text):
        return "url"
    compact = re.sub(r"\s+", "", text)
    dna_chars = sum(1 for c in compact.upper() if c in "ATCGUN")
    if len(compact) > 20 and dna_chars / max(len(compact), 1) > 0.7:
        return "raw_sequence"
    return "gene_name"


def _load_transcript(accession_or_id: str, credentials: dict[str, str | None]) -> bool:
    """Fetch a record, check scope, and store it only if eligible.

    Downstream state is cleared first, so a rejected target can never reuse
    the previous target's transcript, primers or report.
    """
    _reset_transcript_state()
    try:
        cds = fetch_eligible_transcript(accession_or_id, organism, **credentials)
    except IneligibleTranscriptError as exc:
        st.error(str(exc))
        return False
    except NCBIRequestError as exc:
        _show_ncbi_error("Failed to fetch record", exc)
        return False
    except Exception as exc:  # parsing problems, missing CDS, etc.
        _show_ncbi_error("Failed to fetch record", exc)
        return False
    st.session_state.cds = cds
    st.session_state.selected_accession = cds.accession
    return True


def _match_label(verification: dict) -> str:
    """The success label, applied only when both primers map to the CDS."""
    return MATCH_LABEL if verification.get("both_map") else ""


def _match_label_html(cds: CDSResult) -> str:
    return (
        f'<span class="status-pill status-success">{html_escape(MATCH_LABEL)}</span>'
        f' <code>{html_escape(cds.accession)}</code>'
    )


def _ref_links_html(pair: VerifiedPrimerPair) -> str:
    """The citation for a verified pair, with DOI, PMC and PubMed links."""
    links = []
    if pair.doi:
        doi_url = f"https://doi.org/{pair.doi}" if not pair.doi.startswith("http") else pair.doi
        links.append(("DOI", doi_url))
    if pair.source_pmcid:
        links.append((pair.source_pmcid, f"https://www.ncbi.nlm.nih.gov/pmc/articles/{pair.source_pmcid}/"))
    if pair.source_pmid:
        links.append((f"PMID {pair.source_pmid}", f"https://pubmed.ncbi.nlm.nih.gov/{pair.source_pmid}/"))
    if not pair.citation and not links:
        return ""
    link_html = "".join(
        f'<a href="{html_escape(url)}" target="_blank" rel="noopener">{html_escape(text)}</a>'
        for text, url in links
    )
    return (
        '<div class="ref">'
        + (f'<div class="ref-text">{html_escape(pair.citation)}</div>' if pair.citation else "")
        + (f'<div class="ref-links">{link_html}</div>' if link_html else "")
        + "</div>"
    )


def _find_all_occurrences(sequence: str, motif: str) -> list[tuple[int, int]]:
    """Return all non-overlapping motif spans within sequence."""
    spans: list[tuple[int, int]] = []
    if not motif:
        return spans
    start = 0
    while True:
        idx = sequence.find(motif, start)
        if idx == -1:
            break
        spans.append((idx, idx + len(motif)))
        start = idx + len(motif)
    return spans


def _build_highlight_spans(sequence: str, fwd: str, rev_comp: str) -> list[tuple[int, int, str]]:
    """Return sequence spans for forward and reverse-complement highlights."""
    spans: list[tuple[int, int, str]] = []
    occupied: set[int] = set()
    for start, end in _find_all_occurrences(sequence, fwd.lower()):
        spans.append((start, end, "report-highlight-fwd"))
        occupied.update(range(start, end))
    for start, end in _find_all_occurrences(sequence, rev_comp.lower()):
        if any(idx in occupied for idx in range(start, end)):
            continue
        spans.append((start, end, "report-highlight-rc"))
    spans.sort(key=lambda item: item[0])
    return spans


def _apply_text_highlights(sequence: str, spans: list[tuple[int, int, str]]) -> str:
    """Uppercase highlighted sequence spans for plain-text exports."""
    chars = list(sequence.lower())
    for start, end, _ in spans:
        for idx in range(start, min(end, len(chars))):
            chars[idx] = chars[idx].upper()
    return "".join(chars)


def _format_origin_preserving_case(sequence: str, line_width: int = 60, block_size: int = 10) -> str:
    """Format an ORIGIN block without forcing the sequence to lowercase."""
    lines: list[str] = []
    for i in range(0, len(sequence), line_width):
        chunk = sequence[i : i + line_width]
        blocks = [chunk[j : j + block_size] for j in range(0, len(chunk), block_size)]
        lines.append(f"{i + 1:>9} {' '.join(blocks)}")
    return "\n".join(lines)


def _render_sequence_html(
    sequence: str,
    spans: list[tuple[int, int, str]],
    *,
    line_width: int = 60,
    block_size: int | None = None,
    show_origin_numbers: bool = False,
) -> str:
    """Render a highlighted DNA sequence block as HTML."""
    ordered = sorted(spans, key=lambda item: item[0])

    def render_range(start: int, end: int) -> str:
        parts: list[str] = []
        cursor = start
        for span_start, span_end, css_class in ordered:
            if span_end <= start or span_start >= end:
                continue
            seg_start = max(start, span_start)
            seg_end = min(end, span_end)
            if cursor < seg_start:
                parts.append(html_escape(sequence[cursor:seg_start]))
            parts.append(
                f'<span class="{css_class}">{html_escape(sequence[seg_start:seg_end])}</span>'
            )
            cursor = seg_end
        if cursor < end:
            parts.append(html_escape(sequence[cursor:end]))
        return "".join(parts)

    lines: list[str] = []
    for line_start in range(0, len(sequence), line_width):
        line_end = min(line_start + line_width, len(sequence))
        line_html_parts: list[str] = []
        if show_origin_numbers:
            line_html_parts.append(f"{line_start + 1:>9} ")
        if block_size:
            for block_start in range(line_start, line_end, block_size):
                block_end = min(block_start + block_size, line_end)
                line_html_parts.append(render_range(block_start, block_end))
                if block_end < line_end:
                    line_html_parts.append(" ")
        else:
            line_html_parts.append(render_range(line_start, line_end))
        lines.append("".join(line_html_parts))
    return "<br>".join(lines)


def _build_report(
    gene: str, cds: CDSResult, fwd: str, rev: str, reference: str, organism_label: str,
) -> tuple[str, str]:
    """Build plain-text and HTML report outputs."""
    filtered = filter_dna(cds.cds_dna)
    rev_comp = reverse_complement(rev)
    verification = verify_primer_pair(fwd, rev, filtered)
    result_label = _match_label(verification) or "Does not match selected coding sequence"
    checked_sequence = (
        f"{cds.accession} (CDS {cds.cds_start}..{cds.cds_end}"
        + (f", taxid {cds.taxonomy_id}" if cds.taxonomy_id else "")
        + ")"
    )
    link = f"https://www.ncbi.nlm.nih.gov/nuccore/{cds.accession}?from={cds.cds_start}&to={cds.cds_end}"
    org_label = "Human" if "homo" in organism_label.lower() else "Mouse"
    spans = _build_highlight_spans(filtered.lower(), fwd.lower(), rev_comp.lower())
    highlighted_sequence = _apply_text_highlights(filtered, spans)
    origin_block = _format_origin_preserving_case(highlighted_sequence)
    filtered_block = format_filtered_dna(highlighted_sequence)
    origin_block_html = _render_sequence_html(
        filtered.lower(),
        spans,
        line_width=60,
        block_size=10,
        show_origin_numbers=True,
    )
    filtered_block_html = _render_sequence_html(filtered.lower(), spans, line_width=60)
    wrapped_reference = (
        textwrap.fill(reference, width=90, break_long_words=True, break_on_hyphens=True)
        if reference else ""
    )

    lines: list[str] = []
    lines.append(f"Gene: {gene.upper()}")
    lines.append(f"Accession: {checked_sequence}")
    lines.append(f"Link: {link}")
    lines.append(f"Result: {result_label} ({cds.accession})")
    lines.append("")
    lines.append("ORIGIN")
    lines.append(origin_block)
    lines.append("")

    trans = cds.translation
    if trans:
        lines.append('translation="')
        lines.extend(textwrap.wrap(trans, width=60))
        lines[-1] += '"'
        lines.append("")

    lines.append("Filter DNA results:")
    lines.append(f">filtered DNA sequence consisting of {len(filtered)} bases.")
    lines.append(filtered_block)
    lines.append("")

    lines.append(f"{org_label} {gene.upper()} Primer Sequence: Forward : 5'-{fwd}-3'")
    lines.append(f"{org_label} {gene.upper()} Primer Sequence: Reverse : 5'-{rev}-3'")
    lines.append(f"{org_label} {gene.upper()} Primer Sequence: Reverse Comp. : 5'-{rev_comp}-3'")

    if wrapped_reference:
        lines.append("")
        lines.append("Reference:")
        lines.append(wrapped_reference)

    html_parts: list[str] = [
        f'<div class="report-line"><strong>Gene:</strong> {html_escape(gene.upper())}</div>',
        f'<div class="report-line"><strong>Accession:</strong> {html_escape(checked_sequence)}</div>',
        f'<div class="report-line"><strong>Link:</strong> {html_escape(link)}</div>',
        f'<div class="report-line"><strong>Result:</strong> {html_escape(result_label)} '
        f'({html_escape(cds.accession)})</div>',
        '<div class="report-line"><strong>ORIGIN</strong></div>',
        f'<div class="report-pre">{origin_block_html}</div>',
    ]
    if trans:
        trans_html = "<br>".join(html_escape(chunk) for chunk in textwrap.wrap(trans, width=60))
        html_parts.extend([
            '<div class="report-line"><strong>translation</strong></div>',
            f'<div class="report-pre">&quot;{trans_html}&quot;</div>',
        ])
    html_parts.extend([
        '<div class="report-line"><strong>Filter DNA results:</strong></div>',
        f'<div class="report-line">&gt; filtered DNA sequence consisting of {len(filtered)} bases.</div>',
        f'<div class="report-pre">{filtered_block_html}</div>',
        f'<div class="report-line"><strong>{html_escape(org_label)} {html_escape(gene.upper())} Primer Sequence: Forward :</strong> 5&#39;-{html_escape(fwd)}-3&#39;</div>',
        f'<div class="report-line">{html_escape(org_label)} {html_escape(gene.upper())} Primer Sequence: Reverse : 5&#39;-{html_escape(rev)}-3&#39;</div>',
        f'<div class="report-line"><strong>{html_escape(org_label)} {html_escape(gene.upper())} Primer Sequence: Reverse Comp. :</strong> 5&#39;-{html_escape(rev_comp)}-3&#39;</div>',
    ])
    if wrapped_reference:
        html_parts.extend([
            '<div class="report-line"><strong>Reference:</strong></div>',
            f'<div class="report-reference">{html_escape(wrapped_reference)}</div>',
        ])

    return "\n".join(lines), "".join(html_parts)


# ── Layout helpers ───────────────────────────────────────────────────


def _step(num: int, title: str, lede: str = "", *, first: bool = False) -> None:
    """Render a numbered workflow step heading with an optional lede."""
    html = (
        f'<div class="step{" first" if first else ""}">'
        f'<span class="step-num">{num}</span>'
        f'<div class="step-title" role="heading" aria-level="2">{html_escape(title)}</div>'
        "</div>"
    )
    if lede:
        html += f'<p class="step-lede">{lede}</p>'
    st.markdown(html, unsafe_allow_html=True)


def _primer_label(kind: str, name: str, detail: str = "", pill: str = "") -> None:
    """Render the label line above a primer's copyable code block."""
    second = pill or (f'<span class="primer-detail">{html_escape(detail)}</span>' if detail else "")
    st.markdown(
        f'<div class="primer-label"><div class="primer-name"><span class="swatch swatch-{kind}"></span>'
        f"<strong>{html_escape(name)}</strong></div>"
        f'<div class="primer-sub">{second or "&nbsp;"}</div></div>',
        unsafe_allow_html=True,
    )


def _pill(text: str, tone: str) -> str:
    return f'<span class="status-pill status-{tone}">{html_escape(text)}</span>'


def _amplicon_map_html(cds_length: int, fwd_pos: int, fwd_len: int, rc_pos: int, rc_len: int) -> str:
    """Draw the coding sequence with the primer pair and the amplicon between them.

    Positions are 0-based starts on the sense strand, as returned by
    ``find_primer_in_sequence``; the reverse primer is placed by its reverse
    complement.
    """
    total = max(cds_length, 1)
    amp_start = fwd_pos
    amp_end = rc_pos + rc_len
    amplicon = amp_end - amp_start

    def pct(value: int) -> float:
        return max(0.0, min(100.0, value / total * 100))

    left, right = pct(amp_start), pct(amp_end)
    fwd_w = pct(fwd_pos + fwd_len) - left
    rev_w = right - pct(rc_pos)
    label = (
        f"Forward primer at position {fwd_pos}, reverse primer ending at position {amp_end}, "
        f"giving a {amplicon:,} bp amplicon in a {cds_length:,} bp coding sequence."
    )
    return (
        f'<div class="amp-map" role="img" aria-label="{html_escape(label)}">'
        '<div class="amp-head">'
        f'<span class="amp-size">{amplicon:,} bp</span>'
        f'<span class="amp-caption">amplicon in the {cds_length:,} bp coding sequence</span>'
        "</div>"
        '<div class="amp-track">'
        '<div class="amp-cds"></div>'
        f'<div class="amp-span" style="left:{left:.3f}%;width:{right - left:.3f}%"></div>'
        f'<div class="amp-primer amp-fwd" style="left:{left:.3f}%;width:{fwd_w:.3f}%"></div>'
        f'<div class="amp-primer amp-rev" style="left:{right:.3f}%;width:{rev_w:.3f}%"></div>'
        f'<span class="amp-tag fwd" style="left:{left:.3f}%">F</span>'
        f'<span class="amp-tag rev" style="left:{right:.3f}%">R</span>'
        "</div>"
        f'<div class="amp-scale"><span>1</span><span>{cds_length:,}</span></div>'
        "</div>"
    )


BASE_COLORS = {"A": "#0F7B55", "C": "#2F5D7C", "G": "#1B2A26", "T": "#A8325E"}


def _base_composition_html(sequence: str) -> str:
    """A stacked bar and legend for A/C/G/T counts and GC content."""
    upper = sequence.upper()
    total = max(len(upper), 1)
    counts = {base: upper.count(base) for base in "ACGT"}
    gc_pct = (counts["G"] + counts["C"]) / total * 100
    bar = "".join(
        f'<i style="width:{counts[b] / total * 100:.3f}%;background:{BASE_COLORS[b]}"></i>'
        for b in "ACGT"
    )
    legend = "".join(
        f'<span><span class="comp-key" style="background:{BASE_COLORS[b]}"></span>'
        f"<b>{b}</b> {counts[b]:,}</span>"
        for b in "ACGT"
    )
    legend += f"<span><b>GC</b> {gc_pct:.1f}%</span>"
    return (
        '<div class="comp" aria-label="Base composition">'
        f'<div class="comp-bar">{bar}</div>'
        f'<div class="comp-legend">{legend}</div>'
        "</div>"
    )


# ═══════════════════════════════════════════════════════════════════
# TABS
# ═══════════════════════════════════════════════════════════════════

tab_main, tab_filter, tab_calc = st.tabs([
    "Primer Finder",
    "Filter DNA",
    "Sequence Calculator",
])

# ═══════════════════════════════════════════════════════════════════
# TAB 1 — MAIN WORKFLOW
# ═══════════════════════════════════════════════════════════════════

with tab_main:

    # ── STEP 1 — Gene or URL Input ───────────────────────────────────

    _step(
        1,
        "Choose a transcript",
        "Search a gene symbol, or paste a link to an NCBI nucleotide record. "
        f"Works with curated RefSeq mRNA records (NM_) for <em>{html_escape(organism)}</em> "
        "that have an annotated coding sequence.",
        first=True,
    )

    with st.form(key="search_form", border=False):
        col_input, col_btn = st.columns([5, 1], vertical_alignment="bottom")

        with col_input:
            user_input = st.text_input(
                "Gene symbol or NCBI link",
                placeholder="GLI1, or https://www.ncbi.nlm.nih.gov/nuccore/NM_005269.3",
                label_visibility="collapsed",
            )
        with col_btn:
            search_btn = st.form_submit_button("Search", type="primary", width="stretch")

    if search_btn and user_input.strip():
        inp = user_input.strip()
        input_type = _detect_input_type(inp)

        # A new target always clears the previous target and its results.
        _reset_target_state()

        if input_type == "raw_sequence":
            st.error(
                "Pasted sequences aren't accepted in the Primer Finder. Enter a gene "
                "name or an NCBI nuccore URL for a human or mouse RefSeq mRNA (NM_). "
                "The **Filter DNA** and **Sequence Calculator** tabs still accept "
                "pasted sequences."
            )

        elif input_type == "url":
            # ── Direct NCBI URL ──────────────────────────────────────
            credentials = _require_ncbi_credentials()
            accession = parse_ncbi_url(inp)
            if accession:
                st.session_state.input_type = "url"
                with st.spinner(f"Fetching the GenBank record for {accession}…"):
                    if _load_transcript(accession, credentials):
                        st.session_state.gene = st.session_state.cds.accession
            else:
                st.error(
                    "That link doesn't contain an accession. Use a link like "
                    "https://www.ncbi.nlm.nih.gov/nuccore/NM_005269.3"
                )

        else:
            # ── Gene name search ─────────────────────────────────────
            credentials = _require_ncbi_credentials()
            st.session_state.gene = inp
            st.session_state.input_type = "gene_name"
            st.session_state.last_ncbi_query = initial_nucleotide_query(inp, organism)

            with st.spinner("Searching NCBI Nucleotide…"):
                try:
                    st.session_state.summaries = search_nucleotide(
                        inp, organism, retmax=100, **credentials
                    )
                except Exception as e:
                    _show_ncbi_error("NCBI search failed", e)
            if not st.session_state.summaries:
                st.warning(
                    f"No curated RefSeq mRNA (NM_) records for **{organism}** matched "
                    f"**{inp}**. Check the gene symbol or the selected organism."
                )

    # ── Variant selection table ──────────────────────────────────────

    if (st.session_state.input_type == "gene_name"
            and st.session_state.summaries
            and st.session_state.cds is None):

        display_limit = int(st.session_state.variant_result_limit)
        results = st.session_state.summaries[:display_limit]
        total_found = len(st.session_state.summaries)
        st.markdown(
            f'<p class="result-count">{total_found} matching transcript'
            f'{"" if total_found == 1 else "s"}'
            + (f", showing the first {len(results)}" if len(results) < total_found else "")
            + ".</p>",
            unsafe_allow_html=True,
        )

        table_html = '<div class="table-wrap"><table class="variant-table"><thead><tr>'
        table_html += '<th class="idx">#</th><th>Accession</th><th>Description</th>'
        table_html += '<th class="num">Length</th><th>NCBI</th>'
        table_html += "</tr></thead><tbody>"
        for i, r in enumerate(results):
            table_html += "<tr>"
            table_html += f'<td class="idx">{i + 1}</td>'
            table_html += f'<td><code>{html_escape(r["accession"])}</code></td>'
            table_html += f'<td>{html_escape(r["title"])}</td>'
            table_html += f'<td class="num">{r["length"]:,} bp</td>'
            table_html += (
                f'<td><a href="{html_escape(r["link"])}" target="_blank" rel="noopener">'
                f'Open<span class="sr-only"> {html_escape(r["accession"])} in NCBI</span></a></td>'
            )
            table_html += "</tr>"
        table_html += "</tbody></table></div>"
        st.markdown(table_html, unsafe_allow_html=True)

        # Selection UI
        options = [f'{r["accession"]}: {r["title"][:80]} ({r["length"]:,} bp)' for r in results]
        with st.form(key="variant_selection_form", border=False):
            vcol_pick, vcol_go = st.columns([3, 1], vertical_alignment="bottom")
            with vcol_pick:
                selected = st.selectbox("Choose a variant", options, index=0)
            with vcol_go:
                select_btn = st.form_submit_button(
                    "Use Selected Variant", type="primary", width="stretch"
                )

        if select_btn:
            credentials = _require_ncbi_credentials()
            idx = options.index(selected)
            chosen = results[idx]
            with st.spinner(f'Fetching the coding sequence for {chosen["accession"]}…'):
                if _load_transcript(chosen["accession"], credentials):
                    st.rerun()

        ocol_rows, ocol_refine = st.columns([1, 3], vertical_alignment="bottom")
        with ocol_rows:
            st.selectbox(
                "Rows shown",
                options=[10, 50, 100],
                key="variant_result_limit",
            )

        # ── Post-Search Query Refinement ──────────────────────────────
        if st.session_state.last_ncbi_query:
            with ocol_refine:
                with st.expander("Refine the NCBI query"):
                    st.caption(
                        "Edit the Entrez query that produced these results, then run it again. "
                        "The app always adds this scope on the server: "
                        f"`{nucleotide_scope_filter(organism)}`"
                    )
                    refined_query = st.text_input(
                        "NCBI Query String",
                        value=st.session_state.last_ncbi_query,
                        key="refined_query_input",
                    )
                    if st.button("Run Refined Search", key="run_refined_search"):
                        credentials = _require_ncbi_credentials()
                        st.session_state.last_ncbi_query = refined_query
                        with st.spinner("Running the refined query…"):
                            try:
                                refined_results = run_refined_nucleotide_search(
                                    refined_query, organism, retmax=100, **credentials
                                )
                            except Exception as e:
                                _show_ncbi_error("Refined search failed", e)
                            else:
                                if not refined_results:
                                    st.warning(
                                        "The refined query found no curated RefSeq mRNA (NM_) "
                                        f"records for {organism}. Try different terms."
                                    )
                                else:
                                    st.session_state.summaries = refined_results
                                    st.rerun()

    # ── CDS display ──────────────────────────────────────────────────

    cds: CDSResult | None = st.session_state.cds

    # Defense in depth: never enable primer matching or reports for a
    # transcript that is not an in-scope RefSeq mRNA for this organism.
    if cds is not None and not is_active_transcript_in_scope(cds, organism):
        _reset_transcript_state()
        cds = None
        st.error(
            "The selected transcript is not a curated RefSeq mRNA for "
            f"{organism}, so it was cleared. Search again."
        )

    if cds is None and not st.session_state.summaries:
        st.caption(
            "Working with a raw sequence instead? Use the **Filter DNA** or "
            "**Sequence Calculator** tab."
        )

    if cds is not None:
        filtered = filter_dna(cds.cds_dna)
        link = f"https://www.ncbi.nlm.nih.gov/nuccore/{cds.accession}?from={cds.cds_start}&to={cds.cds_end}"
        cds_length = len(filtered)
        protein_size = cds_length // 3
        organism_name = cds.organism or organism
        taxid_note = f"taxid {cds.taxonomy_id}" if cds.taxonomy_id else ""

        st.markdown(
            '<div class="transcript">'
            '<div class="tx-top">'
            f'<span class="tx-acc">{html_escape(cds.accession)}</span>'
            f'<a class="tx-link" href="{html_escape(link)}" target="_blank" rel="noopener">Open in NCBI</a>'
            "</div>"
            f'<div class="tx-desc">{html_escape(cds.description)}</div>'
            '<dl class="tx-facts">'
            f"<div><dt>Coding sequence</dt><dd>{cds_length:,} bp</dd></div>"
            f"<div><dt>Protein</dt><dd>{protein_size:,} aa</dd></div>"
            f"<div><dt>CDS span</dt><dd>{cds.cds_start}..{cds.cds_end}</dd></div>"
            f"<div><dt>Organism</dt><dd><em>{html_escape(organism_name)}</em>"
            f'<span class="tx-sub">{html_escape(taxid_note)}</span></dd></div>'
            "</dl></div>",
            unsafe_allow_html=True,
        )

        with st.expander("View the sequences", expanded=False):
            seq_tabs = st.tabs(
                ["ORIGIN (GenBank format)", "Filtered DNA"]
                + (["Protein translation"] if cds.translation else [])
            )
            with seq_tabs[0]:
                st.code(format_origin_block(filtered), language=None)
            with seq_tabs[1]:
                st.code(format_filtered_dna(filtered), language=None)
            if cds.translation:
                with seq_tabs[2]:
                    st.code(cds.translation, language=None, wrap_lines=True)

        # ── STEP 2 — PMC Primer Search ───────────────────────────────

        pmc_budget = configured_pmc_article_budget()
        _step(
            2,
            "Find published primers",
            "Searches open-access articles in PubMed Central for primer pairs, works out "
            "which primer is forward and which is reverse, and keeps only pairs that bind "
            f"this coding sequence. Each search reads at most {pmc_budget} articles, "
            "including a broader fallback search.",
        )

        pmc_btn = st.button("Search PMC for Primers", type="primary")

        if pmc_btn:
            credentials = _require_ncbi_credentials()
            gene_name = st.session_state.gene
            progress = st.progress(0, text="Searching PubMed Central…")

            def _on_article(done: int, total: int, article: dict) -> None:
                title = article.get("title", "Untitled article")
                progress.progress(
                    min(done / max(total, 1), 1.0),
                    text=f"Reading article {done} of {total}: {title[:60]}…",
                )

            search = search_pmc_for_primer_pairs(
                gene_name,
                organism,
                filtered,
                budget=pmc_budget,
                on_article=_on_article,
                **credentials,
            )
            progress.empty()

            st.session_state.pmc_articles = search.articles
            st.session_state.verified_pairs = search.verified_pairs
            st.session_state.auto_search_done = True
            st.session_state.pmc_search_summary = {
                "articles": search.articles_fetched,
                "budget": search.budget,
                "budget_exhausted": search.budget_exhausted,
                "partial": search.partial,
                "throttled": search.throttled,
                "broad_fallback": "broad" in search.stages_run,
                "notice": search.notice,
            }
            if search.verified_pairs:
                best = search.verified_pairs[0]
                st.session_state.fwd_primer = best.forward
                st.session_state.rev_primer = best.reverse
                st.session_state.reference = best.citation

        summary = st.session_state.pmc_search_summary
        if summary:
            if summary["partial"]:
                st.warning(f"**Partial results.** {summary['notice']}")
            scope_note = (
                f"Read {summary['articles']} PMC article"
                f"{'' if summary['articles'] == 1 else 's'} (limit {summary['budget']})"
            )
            if summary["broad_fallback"]:
                scope_note += ", including the broader gene-mention search"
            if summary["budget_exhausted"]:
                scope_note += ". The article limit was reached"
            st.caption(scope_note + ".")

        # ── Display verified results ─────────────────────────────────

        if st.session_state.verified_pairs:
            pairs = st.session_state.verified_pairs
            st.success(
                f"Found **{len(pairs)}** primer pair{'' if len(pairs) == 1 else 's'} that "
                f"{'binds' if len(pairs) == 1 else 'bind'} this coding sequence. "
                + ("It is" if len(pairs) == 1 else "The first one is")
                + " filled in below."
            )

            for idx, pair in enumerate(pairs):
                exp_title = f"Pair {idx + 1}: {pair.source_pmcid}, {pair.title[:70]}"
                pair_check = verify_primer_pair(pair.forward, pair.reverse, filtered)
                with st.expander(exp_title, expanded=(idx == 0)):
                    if _match_label(pair_check):
                        st.markdown(f'<div class="pill-row">{_match_label_html(cds)}</div>', unsafe_allow_html=True)

                    pc1, pc2, pc3 = st.columns(3)
                    with pc1:
                        _primer_label("fwd", "Forward", f"sense strand, position {pair.fwd_position}")
                        st.code(f"5'-{pair.forward}-3'", language=None, wrap_lines=True)
                    with pc2:
                        _primer_label("rev", "Reverse", f"antisense strand, position {pair.rev_position}")
                        st.code(f"5'-{pair.reverse}-3'", language=None, wrap_lines=True)
                    with pc3:
                        _primer_label("rc", "Reverse Complement", "of the reverse primer")
                        st.code(f"5'-{pair.reverse_comp}-3'", language=None, wrap_lines=True)

                    ref_html = _ref_links_html(pair)
                    if ref_html:
                        st.markdown(ref_html, unsafe_allow_html=True)

                    st.caption("Check that the article used the same species before you rely on this pair.")
                    if st.button("Use this pair for the report", key=f"use_pair_{idx}"):
                        st.session_state.fwd_primer = pair.forward
                        st.session_state.rev_primer = pair.reverse
                        st.session_state.reference = pair.citation
                        st.rerun()

        elif st.session_state.auto_search_done and not st.session_state.verified_pairs:
            if st.session_state.pmc_articles:
                st.warning(
                    "None of the articles had a primer pair that binds this coding sequence. "
                    "Enter primers yourself in step 3."
                )
            elif not (summary and summary["partial"]):
                st.warning("No PMC articles were found for this gene. Enter primers yourself in step 3.")

        if st.session_state.pmc_articles:
            n_articles = len(st.session_state.pmc_articles)
            with st.expander(f"Articles read ({n_articles})", expanded=False):
                lines = []
                for art in st.session_state.pmc_articles:
                    pmcid = art.get("pmcid", "")
                    doi = art.get("doi", "")
                    links_parts = []
                    if pmcid:
                        pmc_url = f"https://www.ncbi.nlm.nih.gov/pmc/articles/{pmcid}/"
                        links_parts.append(f"[{pmcid}]({pmc_url})")
                    if doi:
                        doi_url = f"https://doi.org/{doi}" if not doi.startswith("http") else doi
                        links_parts.append(f"[DOI]({doi_url})")
                    link_str = ", ".join(links_parts)
                    lines.append(f"- {art['title']}" + (f" ({link_str})" if link_str else ""))
                st.markdown("\n".join(lines))

        # ── STEP 3 — Manual Primer Input ─────────────────────────────

        _step(
            3,
            "Check your primers",
            "Filled in from step 2 when a pair was found. You can edit them or enter your own; "
            "they are checked against the coding sequence as you type.",
        )

        primer_box = st.container(key="primer-inputs")
        pcol1, pcol2 = primer_box.columns(2)
        with pcol1:
            fwd_input = st.text_input(
                "Forward Primer",
                value=st.session_state.fwd_primer,
                placeholder="e.g. AGCGTGAGCCTGAATCTGTG",
            )
        with pcol2:
            rev_input = st.text_input(
                "Reverse Primer",
                value=st.session_state.rev_primer,
                placeholder="e.g. CAGCATGTACTGGGCTTTGAA",
            )

        ref_input = st.text_area(
            "Reference",
            value=st.session_state.reference,
            height=80,
            placeholder="Paste the full citation for the primer source",
        )

        with st.expander("Pull primers out of pasted text", expanded=False):
            raw_snippet = st.text_area(
                "Paste methods or table text that has primers written as 5'-…-3'",
                height=120,
                placeholder="Forward primer: 5'-AGCGTGAGCCTGAATCTGTG-3'\nReverse primer: 5'-CAGCATGTACTGGGCTTTGAA-3'",
                key="raw_snippet",
            )
            if raw_snippet:
                found_directed = extract_primers_with_direction(raw_snippet)
                if found_directed:
                    st.markdown("**Sequences found**")
                    for ep in found_directed:
                        dir_label = f" {ep.direction}" if ep.direction else ""
                        if ep.direction == "forward":
                            pos = find_primer_in_sequence(ep.sequence, filtered)
                            tag = (
                                _pill(f"Matches sense strand, position {pos}", "success")
                                if pos is not None
                                else _pill("Doesn't match the sense strand", "warning")
                            )
                        elif ep.direction == "reverse":
                            pos = find_primer_in_sequence(ep.sequence, reverse_complement(filtered))
                            tag = (
                                _pill(f"Matches antisense strand, position {pos}", "success")
                                if pos is not None
                                else _pill("Doesn't match the antisense strand", "warning")
                            )
                        else:
                            pos, strand = find_primer_on_either_strand(ep.sequence, filtered)
                            tag = (
                                _pill(f"Matches {strand} strand, position {pos}", "success")
                                if pos is not None
                                else _pill("Not in the coding sequence", "warning")
                            )
                        st.markdown(f'`{ep.sequence}`{dir_label} &nbsp;{tag}', unsafe_allow_html=True)

                    fwd_c = [ep for ep in found_directed if ep.direction == "forward"]
                    rev_c = [ep for ep in found_directed if ep.direction == "reverse"]
                    if fwd_c and rev_c:
                        result = verify_primer_pair(fwd_c[0].sequence, rev_c[0].sequence, filtered)
                        if result["both_map"]:
                            st.success(
                                f"{MATCH_LABEL} ({cds.accession}): pair found in pasted text."
                            )
                            if st.button("Use this pair"):
                                st.session_state.fwd_primer = result["forward_seq"]
                                st.session_state.rev_primer = result["reverse_seq"]
                                st.rerun()
                else:
                    st.warning("No primers written as 5'-…-3' were found in the pasted text.")

        if fwd_input and rev_input:
            fwd_clean = filter_dna(fwd_input.strip()).upper()
            rev_clean = filter_dna(rev_input.strip()).upper()
            result = verify_primer_pair(fwd_clean, rev_clean, filtered)
            rev_comp = reverse_complement(rev_clean)

            vcol1, vcol2, vcol3 = st.columns(3)
            with vcol1:
                if result["fwd_maps"]:
                    pill = _pill(f"Sense strand, position {result['fwd_sense_pos']}", "success")
                elif result["fwd_antisense_pos"] is not None:
                    pill = _pill("Only on the antisense strand", "error")
                else:
                    pill = _pill("Not in the coding sequence", "error")
                _primer_label("fwd", "Forward", pill=pill)
                st.code(f"5'-{fwd_clean}-3'", language=None, wrap_lines=True)
            with vcol2:
                if result["rev_maps"]:
                    pill = _pill(
                        f"Antisense strand, position {result['reverse_antisense_binding_pos']}", "success"
                    )
                elif result["rev_sense_pos"] is not None:
                    pill = _pill("Only on the sense strand", "error")
                else:
                    pill = _pill("Not in the coding sequence", "error")
                _primer_label("rev", "Reverse", pill=pill)
                st.code(f"5'-{rev_clean}-3'", language=None, wrap_lines=True)
            with vcol3:
                _primer_label("rc", "Reverse Complement", "of the reverse primer")
                st.code(f"5'-{rev_comp}-3'", language=None, wrap_lines=True)

            if not result["fwd_maps"] and result["fwd_antisense_pos"] is not None:
                st.caption("A forward primer has to match the sense strand of the coding sequence.")
            if not result["rev_maps"] and result["rev_sense_pos"] is not None:
                st.caption(
                    "A reverse primer has to bind the antisense strand. Check that it isn't "
                    "already written as its reverse complement."
                )

            if result["both_map"]:
                _fwd_p = result["fwd_sense_pos"]
                _rev_rc_p = find_primer_in_sequence(rev_comp, filtered)
                st.success(f"{_match_label(result)} ({cds.accession})")
                if _fwd_p is not None and _rev_rc_p is not None:
                    st.markdown(
                        _amplicon_map_html(cds_length, _fwd_p, len(fwd_clean), _rev_rc_p, len(rev_comp)),
                        unsafe_allow_html=True,
                    )
                st.markdown(
                    '<div class="check-note">Before you order, check the sequence and the '
                    "primer source yourself, including the species the article used.</div>",
                    unsafe_allow_html=True,
                )

        # ── STEP 4 — Generate Report ─────────────────────────────────

        _step(
            4,
            "Download the report",
            "The report lists the transcript, its coding sequence with both primer sites "
            "highlighted, the protein translation, the primers and the reference.",
        )

        generate_btn = st.button("Generate Report", type="primary")
        if generate_btn:
            if not fwd_input or not rev_input:
                st.error("Enter both primers in step 3 to make a report.")
            else:
                fwd_clean = filter_dna(fwd_input.strip()).upper()
                rev_clean = filter_dna(rev_input.strip()).upper()
                verification = verify_primer_pair(fwd_clean, rev_clean, filtered)
                if not verification["both_map"]:
                    st.error(
                        "Both primers have to match the coding sequence before you can make a "
                        "report. Fix the primers marked in step 3."
                    )
                else:
                    report_text, report_html = _build_report(
                        gene=st.session_state.gene,
                        cds=cds,
                        fwd=fwd_clean,
                        rev=rev_clean,
                        reference=ref_input.strip(),
                        organism_label=organism,
                    )
                    st.session_state.final_report = report_text
                    st.session_state.final_report_html = report_html

        if st.session_state.final_report:
            report_basename = f"{st.session_state.gene.upper()}_primer_report"
            pdf_bytes = build_report_pdf(st.session_state.final_report)
            docx_bytes = build_report_docx(st.session_state.final_report)
            st.markdown(f'<div class="pill-row">{_match_label_html(cds)}</div>', unsafe_allow_html=True)
            dcol1, dcol2, dcol3 = st.columns(3)
            with dcol1:
                st.download_button(
                    label="Download PDF",
                    data=pdf_bytes,
                    file_name=f"{report_basename}.pdf",
                    mime="application/pdf",
                    width="stretch",
                )
            with dcol2:
                st.download_button(
                    label="Download Word file",
                    data=docx_bytes,
                    file_name=f"{report_basename}.docx",
                    mime="application/vnd.openxmlformats-officedocument.wordprocessingml.document",
                    width="stretch",
                )
            with dcol3:
                st.download_button(
                    label="Download .txt",
                    data=st.session_state.final_report,
                    file_name=f"{report_basename}.txt",
                    mime="text/plain",
                    width="stretch",
                )
            st.markdown(
                f'<div class="report-box">{st.session_state.final_report_html}</div>',
                unsafe_allow_html=True,
            )

    elif st.session_state.gene and st.session_state.input_type != "gene_name":
        st.warning("No coding sequence was found for that record. Check the link and try again.")


# ═══════════════════════════════════════════════════════════════════
# TAB 2 — FILTER DNA UTILITY
# ═══════════════════════════════════════════════════════════════════

with tab_filter:
    st.markdown(
        '<div class="tool-title" role="heading" aria-level="2">Filter DNA</div>'
        '<p class="step-lede">Paste a sequence in any format. FASTA header lines (starting '
        "with &gt;) are skipped, and every other character that isn't A, C, G, T or U is "
        "removed, including numbers, spaces and line breaks. Based on the "
        '<a href="http://www.bioinformatics.org/sms2/filter_dna.html" target="_blank" rel="noopener">'
        "SMS2 Filter DNA</a> tool.</p>",
        unsafe_allow_html=True,
    )

    filter_input = st.text_area(
        "Sequence to filter",
        height=200,
        placeholder=(
            ">NM_005269.3 Homo sapiens GLI1\n"
            "   1 atgttcaact cgatgacccc accaccaatc agtagctatg\n"
            "  61 gcgagccctg ctgtctccgg ..."
        ),
        key="filter_dna_input",
    )

    fcol1, fcol2 = st.columns([1, 1])
    with fcol1:
        case_option = st.radio("Letter case", ["lowercase", "UPPERCASE", "As-is"], horizontal=True)
    with fcol2:
        line_width_filter = st.number_input(
            "Characters per line", min_value=0, value=60, step=10,
            help="Set to 0 to return one continuous line.",
        )

    if filter_input:
        cleaned = filter_dna(filter_input)
        if case_option == "lowercase":
            cleaned = cleaned.lower()
        elif case_option == "UPPERCASE":
            cleaned = cleaned.upper()

        base_count = len(cleaned)

        # Wrap if requested
        if line_width_filter > 0:
            display_seq = "\n".join(
                cleaned[i : i + line_width_filter]
                for i in range(0, len(cleaned), line_width_filter)
            )
        else:
            display_seq = cleaned

        st.markdown(
            f'<div class="util-result">'
            f'<div class="util-result-label">Filtered DNA <span>{base_count:,} bases</span></div>'
            f'<div class="util-result-seq">{display_seq}</div>'
            f"</div>",
            unsafe_allow_html=True,
        )
        st.markdown(_base_composition_html(cleaned), unsafe_allow_html=True)

        st.download_button(
            label="Download filtered sequence",
            data=display_seq,
            file_name="filtered_dna.txt",
            mime="text/plain",
        )

    else:
        st.markdown('<p class="empty">The cleaned sequence and its base composition show up here.</p>',
                    unsafe_allow_html=True)


# ═══════════════════════════════════════════════════════════════════
# TAB 3 — SEQUENCE CALCULATOR
# ═══════════════════════════════════════════════════════════════════

with tab_calc:
    st.markdown(
        '<div class="tool-title" role="heading" aria-level="2">Sequence Calculator</div>'
        '<p class="step-lede">Paste a DNA sequence to get its reverse, complement and '
        "reverse complement. FASTA header lines and non-DNA characters are removed first.</p>",
        unsafe_allow_html=True,
    )

    calc_input = st.text_area(
        "DNA sequence",
        height=150,
        placeholder="ATGTTCAACTCGATGACCCCACCACCAATC",
        key="calc_input",
    )

    calc_case = st.radio(
        "Letter case", ["Preserve original", "lowercase", "UPPERCASE"],
        horizontal=True, key="calc_case",
    )

    if calc_input:
        clean_seq = filter_dna(calc_input)
        if not clean_seq:
            st.error("That text has no DNA letters (A, C, G, T or U). Paste a DNA sequence.")
        else:
            seq_reverse = reverse_only(clean_seq)
            seq_complement = complement_only(clean_seq)
            seq_rc = reverse_complement(clean_seq)

            if calc_case == "lowercase":
                seq_reverse = seq_reverse.lower()
                seq_complement = seq_complement.lower()
                seq_rc = seq_rc.lower()
                clean_seq = clean_seq.lower()
            elif calc_case == "UPPERCASE":
                seq_reverse = seq_reverse.upper()
                seq_complement = seq_complement.upper()
                seq_rc = seq_rc.upper()
                clean_seq = clean_seq.upper()

            for label, detail, seq in (
                ("Input", f"{len(clean_seq):,} bases", clean_seq),
                ("Reverse", "read 3' to 5'", seq_reverse),
                ("Complement", "paired bases, same direction", seq_complement),
                ("Reverse Complement", "the opposite strand, read 5' to 3'", seq_rc),
            ):
                st.markdown(
                    f'<div class="util-result">'
                    f'<div class="util-result-label">{label} <span>{detail}</span></div>'
                    f'<div class="util-result-seq">{seq}</div>'
                    f"</div>",
                    unsafe_allow_html=True,
                )

            all_output = (
                f"Input ({len(clean_seq)} bases):\n{clean_seq}\n\n"
                f"Reverse:\n{seq_reverse}\n\n"
                f"Complement:\n{seq_complement}\n\n"
                f"Reverse Complement:\n{seq_rc}\n"
            )
            st.download_button(
                label="Download all results",
                data=all_output,
                file_name="sequence_calculations.txt",
                mime="text/plain",
            )

    else:
        st.markdown('<p class="empty">The reverse, complement and reverse complement show up here.</p>',
                    unsafe_allow_html=True)
