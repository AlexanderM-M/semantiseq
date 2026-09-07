#!/usr/bin/env python3
"""Fill evidence-backed draft sections; final updates require the completed audit."""
from __future__ import annotations

import argparse
import csv
import copy
import hashlib
import json
import os
import re
import shutil
import statistics
import subprocess
import xml.etree.ElementTree as ET
from zipfile import ZipFile, ZIP_DEFLATED
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

from benchmark_v2 import load_cases, tools_for
from summarize_v2 import validate

ROOT = Path(__file__).resolve().parents[2]
MANUSCRIPT = ROOT / "paper/manuscript"
RESULTS = ROOT / "paper/results/v2"
WORD_REFERENCE = MANUSCRIPT / "bioadv-word-template.docx"
if not WORD_REFERENCE.is_file():
    WORD_REFERENCE = MANUSCRIPT / "preserved-word-layout.docx"


def run(command, **kwargs):
    result = subprocess.run(command, capture_output=True, text=True, **kwargs)
    if result.returncode:
        raise RuntimeError(f"Command failed: {command}\n{result.stdout[-3000:]}\n{result.stderr[-3000:]}")
    return result.stdout


def load_validated(require_final):
    cases = load_cases(ROOT / "paper/work-v2")
    groups, definitions = defaultdict(list), defaultdict(list)
    for case in cases:
        definitions[case["sample"]].append(case)
    inputs = []
    for path in sorted(RESULTS.glob("measurements-*.tsv")):
        with path.open(newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        for row in rows:
            groups[row["sample"]].append(row)
        inputs.append({"path": str(path.relative_to(ROOT)),
                       "sha256": hashlib.sha256(path.read_bytes()).hexdigest()})
    accepted, complete = [], []
    for sample, sample_cases in definitions.items():
        expected = sum(len(tools_for(c)) * (3 if c["performance"] == "true" else 1)
                       for c in sample_cases)
        if len(groups[sample]) != expected:
            continue
        validate(groups[sample], sample_cases, 3)
        accepted.extend(groups[sample])
        complete.append(sample)
    status = json.loads((RESULTS / "run-status.json").read_text())
    final = status["state"].startswith("complete;")
    if require_final and not final:
        raise RuntimeError("Final benchmark audit has not completed; manuscript unchanged")
    if final:
        validate(accepted, cases, 3)
        if len(accepted) != 769 or not (RESULTS / "input-files.tsv").is_file():
            raise RuntimeError("Incomplete final evidence")
    return accepted, complete, final, inputs


def outcome(rows, tool, case):
    selected = {}
    for row in rows:
        if row["tool"] == tool and row["case"] == case and row["status"] == "ok":
            selected[row["sample"]] = row["correct"] == "true"
    return f"{sum(selected.values())}/{len(selected)}"


def medians(rows, tool, case, field):
    groups = defaultdict(list)
    for row in rows:
        if row["tool"] == tool and row["case"] == case and row["status"] == "ok":
            groups[row["sample"]].append(float(row[field]))
    return {sample: statistics.median(values) for sample, values in groups.items()}


def substitutions(rows, complete, final):
    unique = {(r["sample"], r["case"]) for r in rows if r["tool"] == "SemantiSeq"}
    alignments = {pair for pair in unique if pair[0].startswith("Sample")}
    variants = unique - alignments
    if len(variants) != 75:
        raise RuntimeError("The validated variant evaluation is required for this draft")
    values = {}
    if final:
        values["DRAFT_STATUS"] = (
            "Full benchmark validated; author declarations and public archival details remain pending."
        )
        values["ABSTRACT_RESULTS"] = (
            "SemantiSeq matched the expected outcomes in all 125 constructed cases spanning "
            "five BAM samples, nine structural-variant callsets, and reference-matched ClinVar "
            "indels. Comparisons with established tools expose task-dependent differences "
            "in coverage and resource use."
        )
        values["CORRECTNESS_RESULTS"] = (
            "The complete matrix contained 769 planned rows: 759 measured comparisons and "
            "ten unsupported Picard sorting entries. All measured comparisons produced valid "
            "verdicts and positive memory estimates, and repeated verdicts were consistent. "
            "SemantiSeq matched the expected outcome in all 125 cases: 50 alignment and "
            "75 variant cases. These counts describe the constructed tasks and do not "
            "estimate general error rates (Fig. 1)."
        )
    else:
        values["DRAFT_STATUS"] = (
            "Benchmark in progress. Only complete, validated sample groups are reported; "
            "final BAM/CRAM results and figures are pending."
        )
        values["ABSTRACT_RESULTS"] = (
            "In the completed variant evaluation, SemantiSeq matched the expected outcomes "
            "in all 75 cases, including encoding, genotype, and normalization controls. "
            "[Final BAM/CRAM results are pending.]"
        )
        values["CORRECTNESS_RESULTS"] = (
            f"At draft preparation, complete validated groups cover {len(variants)} variant "
            f"cases and {len(alignments)} alignment cases. SemantiSeq matched the expected "
            f"outcome in all {len(unique)} of these cases. Partial results from unfinished "
            "sample groups are excluded. **[PENDING: final 125-case evaluation, full matrix "
            "validation, and Figure 1.]**"
        )
    values["VARIANT_RESULTS"] = (
        "Across all nine SV callsets, SemantiSeq accepted preserving encodings, record "
        "reordering, and provenance changes, and detected record removal, genotype and "
        "QUAL changes, and added structural FILTER definitions. The bcftools record-text "
        "baseline agreed with the record-level controls but accepted the header-only "
        "change, consistent with its exclusion of header semantics. Both normalization-aware "
        "methods accepted the padded ClinVar alleles after normalization and rejected the "
        "record-removal control. SHA-256 distinguished byte-changing transformations "
        "irrespective of whether the declared task considered them equivalent."
    )
    n = len([sample for sample in complete if sample.startswith("Sample")])
    values["ALIGNMENT_COMPARATORS"] = (
        f"For the {n} completed BAM samples, configured SAMtools agreed with query-name "
        f"sorting in {outcome(rows, 'samtools-semantic', 'queryname_sort')} comparisons and "
        f"position perturbations in {outcome(rows, 'samtools-semantic', 'position')}, but "
        f"with the selected duplicate-flag perturbation in "
        f"{outcome(rows, 'samtools-semantic', 'flag')}. Configured Picard agreed with "
        f"BAM–CRAM conversion in {outcome(rows, 'Picard-configured', 'bam_cram')}, "
        f"the selected MAPQ perturbation in {outcome(rows, 'Picard-configured', 'mapping_quality')}, "
        f"and auxiliary-tag perturbation in {outcome(rows, 'Picard-configured', 'aux_tag')}. "
        "These outcomes reflect the tested fields and configurations; they do not establish "
        "a universal accuracy ranking."
    ) if n else "**[PENDING: alignment comparator results.]**"
    runtime = medians(rows, "SemantiSeq", "vcf_bcf", "seconds")
    memory = medians(rows, "SemantiSeq", "vcf_bcf", "peak_rss_bytes")
    values["RESOURCE_RESULTS"] = (
        f"Across the nine VCF–BCF comparisons, per-sample median SemantiSeq runtime was "
        f"{min(runtime.values()):.2f}–{max(runtime.values()):.2f} s and estimated peak RSS was "
        f"{min(memory.values())/2**20:.1f}–{max(memory.values())/2**20:.1f} MiB. "
        "These small callsets principally demonstrate practical invocation costs, "
        "rather than large-scale variant throughput. "
    )
    if final:
        t = medians(rows, "SemantiSeq", "recompression", "seconds")["Sample5"]
        m = medians(rows, "SemantiSeq", "recompression", "peak_rss_bytes")["Sample5"]
        st = medians(rows, "samtools-semantic", "recompression", "seconds")["Sample5"]
        values["RESOURCE_RESULTS"] += (
            f"For the largest BAM recompression pair, SemantiSeq required a median "
            f"{t/60:.1f} min with {m/2**20:.1f} MiB estimated peak RSS; configured "
            f"order-independent SAMtools required {st:.1f} s. SemantiSeq's broader "
            "comparison scope comes with a substantial runtime cost in this setting. "
            "Figure 2 presents all repeats and resource estimates."
        )
    else:
        values["RESOURCE_RESULTS"] += (
            "**[PENDING: complete BAM recompression and CRAM runtime/memory results, "
            "repeat variability, and Figure 2. Historical v1 timings are not pooled "
            "with this experiment.]**"
        )
    for number in (1, 2):
        values[f"FIGURE{number}_STATUS"] = (
            "" if final else "**[Final figure pending benchmark validation.]**"
        )
    return values


def pandoc(text, output_format, *extra):
    return run(["pandoc", "--from=markdown", f"--to={output_format}", *extra], input=text)


def author_block():
    metadata = json.loads((MANUSCRIPT / "authors.json").read_text())
    byline = []
    for author in metadata["authors"]:
        markers = [str(number) for number in author["affiliations"]]
        if author["equal_first"]:
            markers.append("†")
        byline.append(author["name"] + "^" + ",".join(markers) + "^")
    blocks = [("Author-Group", ", ".join(byline))]
    blocks.extend(("Author-Affiliation", f"^{number}^ {affiliation}")
                  for number, affiliation in metadata["affiliations"].items())
    blocks.extend([("corrs-au", "† " + metadata["equal_contribution"]),
                   ("corrs-au", metadata["correspondence"])])
    return "\n\n".join(f'::: {{custom-style="{style}"}}\n{text}\n:::'
                         for style, text in blocks)


def format_word(path):
    """Use the supplied journal template styles, front table, and page geometry."""
    ns = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
    ET.register_namespace("w", ns)
    ET.register_namespace("r", "http://schemas.openxmlformats.org/officeDocument/2006/relationships")
    ET.register_namespace("m", "http://schemas.openxmlformats.org/officeDocument/2006/math")

    def tag(name):
        return f"{{{ns}}}{name}"

    def child(parent, name, **attributes):
        element = parent.find(tag(name))
        if element is None:
            element = ET.SubElement(parent, tag(name))
        for key, value in attributes.items():
            element.set(tag(key), str(value))
        return element

    with ZipFile(path) as archive:
        files = {name: archive.read(name) for name in archive.namelist()}
    with ZipFile(WORD_REFERENCE) as archive:
        reference = ET.fromstring(archive.read("word/document.xml"))
    doc = ET.fromstring(files["word/document.xml"])
    body = doc.find(tag("body"))
    section = child(body, "sectPr")
    front_section = copy.deepcopy(section)
    child(front_section, "cols", num=1)
    child(section, "type", val="continuous")
    child(section, "cols", num=2, space=360)
    paragraphs = body.findall(tag("p"))
    intro = next(p for p in paragraphs
                 if "".join(p.itertext()).strip().endswith("Introduction"))
    intro_index = list(body).index(intro)
    front = list(body)[:intro_index]
    for element in front:
        body.remove(element)
    table = copy.deepcopy(reference.find(tag("body") + "/" + tag("tbl")))
    cells = table.findall(".//" + tag("tc"))
    if len(cells) != 1:
        raise RuntimeError("Expected the journal template's single-cell front matter")
    cell = cells[0]
    for element in list(cell):
        if element.tag != tag("tcPr"):
            cell.remove(element)

    def style(paragraph, name):
        props = child(paragraph, "pPr")
        child(props, "pStyle", val=name)
        # Pandoc writes the section numbers; avoid numbering them a second time.
        child(child(props, "numPr"), "numId", val=0)

    def plain(text, name):
        paragraph = ET.Element(tag("p"))
        style(paragraph, name)
        child(child(paragraph, "r"), "t").text = text
        return paragraph

    cell.append(plain("Sequence analysis", "Subtitle"))
    in_abstract = False
    for paragraph in front:
        if paragraph.tag != tag("p"):
            continue
        content = "".join(paragraph.itertext()).strip()
        props = child(paragraph, "pPr")
        old_style = child(props, "pStyle").get(tag("val"), "")
        if old_style == "Date" or content.startswith("Draft status:"):
            continue
        if content == "Abstract":
            in_abstract = True
            style(paragraph, "Abstract-Head")
        elif in_abstract:
            style(paragraph, "Abstract-Text")
        elif old_style not in {"Title", "Author-Group", "Author-Affiliation", "corrs-au"}:
            style(paragraph, "corrs-au")
        cell.append(paragraph)
    break_paragraph = ET.Element(tag("p"))
    child(break_paragraph, "pPr").append(front_section)
    for index, element in enumerate([
        plain("Bioinformatics Advances — Application Note", "article-info"),
        plain("Author draft; publication details pending", "article-info"),
        table, break_paragraph,
    ]):
        body.insert(index, element)

    first = True
    for paragraph in body.findall(tag("p")):
        if paragraph in [body[0], body[1], break_paragraph]:
            continue
        content = "".join(paragraph.itertext()).strip()
        props = child(paragraph, "pPr")
        name = child(props, "pStyle").get(tag("val"), "")
        if content in {"Acknowledgements", "Conflict of interest", "Funding",
                       "Data availability", "Ethics and consent", "Author contributions"}:
            style(paragraph, "AckHead")
            first = True
        elif content == "References":
            style(paragraph, "RefHead")
        elif name.startswith("Heading"):
            style(paragraph, name)
            first = True
        elif name == "Bibliography":
            style(paragraph, "RefText")
        elif name in {"BodyText", "FirstParagraph", "Normal", ""}:
            style(paragraph, "para-first" if first else "para1")
            first = False
        if content.startswith("Figure 1.") or content.startswith("Figure 2."):
            style(paragraph, "FigureCaption")
        if content == "Figure captions":
            figure_break = ET.Element(tag("p"))
            child(figure_break, "pPr").append(copy.deepcopy(section))
            body.insert(list(body).index(paragraph), figure_break)
            child(section, "cols", num=1)
    for name in files:
        if name.startswith("word/header") and name.endswith(".xml"):
            files[name] = files[name].replace(b"Article short title", b"SemantiSeq")
    files["word/document.xml"] = ET.tostring(doc, encoding="utf-8", xml_declaration=True)
    temporary = path.with_suffix(".tmp.docx")
    with ZipFile(temporary, "w", compression=ZIP_DEFLATED) as archive:
        for name, data in files.items():
            archive.writestr(name, data)
    temporary.replace(path)


def build_pdf(text, final):
    bib = str(MANUSCRIPT / "references.bib")
    csl = str(MANUSCRIPT / "author-date.csl")
    abstract = text.split("# Abstract {.unnumbered}\n", 1)[1].split("**Keywords:**", 1)[0].strip()
    body = text.split("# Introduction\n", 1)[1]
    body = "# Introduction\n" + body
    body, captions = body.split("# Figure captions {.unnumbered}\n", 1)
    captions = captions.split("# References {.unnumbered}\n", 1)[0].strip()
    body += "\n# References {.unnumbered}\n\n::: {#refs}\n:::\n"
    abstract_tex = pandoc(abstract, "latex")
    body_tex = pandoc(body, "latex", "--citeproc", "--bibliography", bib, "--csl", csl)
    caption_parts = re.split(r"\*\*Figure [12]\. ", captions)[1:]
    figures = []
    for index, caption in enumerate(caption_parts, 1):
        caption = caption.replace("**", "").strip()
        caption_tex = pandoc(caption, "latex").strip()
        filename = "figure1-task-coverage" if index == 1 else "figure2-resources"
        if final:
            image = ROOT / "paper/figures/v2" / (filename + ".pdf")
            if not image.is_file():
                raise RuntimeError(f"Missing final figure: {image}")
            visual = r"\includegraphics[width=\textwidth]{" + str(image) + "}"
        else:
            visual = (
                r"\fbox{\parbox[c][6.0cm][c]{0.95\textwidth}{\centering "
                f"Figure {index}: reserved for validated benchmark results."
                r"\\No preliminary or historical measurements are plotted here.}}"
            )
        figures.append(r"\begin{figure*}[p]\centering" + "\n" + visual + "\n" +
                       r"\caption{" + caption_tex + "}\n" + r"\end{figure*}")
    template = MANUSCRIPT / "template/oup-authoring-template"
    preamble = (MANUSCRIPT / "journal-layout.tex").read_text()
    byline, affiliations = pandoc(author_block(), "latex").split("\n\n", 1)
    author_tex = (r"{\fontsize{12}{14}\selectfont " + byline + r"\par}" +
                  r"\vspace{4pt}{\fontsize{9}{11}\selectfont " + affiliations + r"\par}")
    preamble = preamble.replace("AUTHOR_BLOCK", author_tex)
    latex = preamble.replace("ABSTRACT", abstract_tex) + body_tex + "\n" + "\n".join(figures) + "\n\\end{document}\n"
    (MANUSCRIPT / "manuscript.tex").write_text(latex)
    env = os.environ.copy()
    env["TEXINPUTS"] = os.pathsep.join(
        [str(template), str(template.parent / "dependencies") + "//", env.get("TEXINPUTS", "")]
    )
    env["TEXMFVAR"] = "/tmp/semantiseq-texmf-var"
    env["TEXMFCONFIG"] = "/tmp/semantiseq-texmf-config"
    for _ in range(2):
        result = subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error",
                                 "manuscript.tex"], cwd=MANUSCRIPT, env=env,
                                capture_output=True, text=True)
        (MANUSCRIPT / "build.log").write_text(result.stdout + result.stderr)
        if result.returncode:
            raise RuntimeError("PDF build failed; see paper/manuscript/build.log")
    log = (MANUSCRIPT / "manuscript.log").read_text()
    return int(re.search(r"Output written on manuscript.pdf \((\d+) pages?", log).group(1))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--require-final", action="store_true")
    parser.add_argument("--no-render", action="store_true")
    args = parser.parse_args()
    rows, complete, final, inputs = load_validated(args.require_final)
    text = (MANUSCRIPT / "manuscript.template.md").read_text()
    text = text.replace("{{AUTHOR_BLOCK}}", author_block())
    for key, value in substitutions(rows, complete, final).items():
        text = text.replace("{{" + key + "}}", value)
    if re.search(r"\{\{[A-Z_0-9]+\}\}", text):
        raise RuntimeError("Unfilled automatic result placeholder")
    abstract = text.split("# Abstract {.unnumbered}\n", 1)[1].split("**Keywords:**", 1)[0]
    abstract_words = len(re.findall(r"\S+", abstract))
    if abstract_words > 200:
        raise RuntimeError(f"Abstract exceeds journal limit: {abstract_words} words")
    output = MANUSCRIPT / "manuscript.md"
    if final and output.exists():
        history = MANUSCRIPT / "history"
        history.mkdir(exist_ok=True)
        stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
        for name in ("manuscript.md", "manuscript.pdf", "manuscript.docx"):
            path = MANUSCRIPT / name
            if path.exists():
                shutil.copy2(path, history / (stamp + "-" + name))
    output.write_text(text)
    pages = None
    if not args.no_render:
        illustrated = text
        if final:
            for index, filename in [(1, "figure1-task-coverage"), (2, "figure2-resources")]:
                image = ROOT / "paper/figures/v2" / (filename + ".png")
                if not image.is_file():
                    raise RuntimeError(f"Missing final figure: {image}")
                illustrated = illustrated.replace(
                    f"**Figure {index}. ", f"![]({image})\n\n**Figure {index}. "
                )
        run(["pandoc", "--from=markdown", "--number-sections", "--citeproc",
             "--reference-doc", str(WORD_REFERENCE),
             "--bibliography", str(MANUSCRIPT / "references.bib"), "--csl", str(MANUSCRIPT / "author-date.csl"),
             "-o", str(MANUSCRIPT / "manuscript.docx")], input=illustrated)
        format_word(MANUSCRIPT / "manuscript.docx")
        rendered = pandoc(illustrated, "gfm", "--citeproc", "--bibliography",
                          str(MANUSCRIPT / "references.bib"), "--csl",
                          str(MANUSCRIPT / "author-date.csl"))
        (MANUSCRIPT / "manuscript-readable.md").write_text(rendered)
        pages = build_pdf(text, final)
    status = dict(updated_utc=datetime.now(timezone.utc).isoformat(),
                  benchmark_final=final, manuscript_submission_ready=False,
                  completed_samples=sorted(complete), validated_rows=len(rows),
                  abstract_words=abstract_words, pdf_pages=pages,
                  application_note_page_limit_met=pages is not None and pages <= 4,
                  input_measurement_hashes=inputs,
                  unresolved="Corresponding author/email, final name spelling, individual contributions, "
                             "declarations, public data/source archive; "
                             "final benchmark results if benchmark_final=false")
    (MANUSCRIPT / "draft-status.json").write_text(json.dumps(status, indent=2) + "\n")
    print(json.dumps({k: v for k, v in status.items() if k != "input_measurement_hashes"}, indent=2))


if __name__ == "__main__":
    main()
