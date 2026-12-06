"""Make the four Lockbox C panel specs from the unmodified original files in LockboxC_Data/raw/.

Reads: the two Europe PMC full-text XML files (in-text tables), the Tangpeerachaikul S4 workbook and the Lin
supplementary PDF (text layer, via pdftotext -layout). Writes, per panel, a spec JSON for
build_lockbox_panel.py (cell strings are the point estimates: the number, with a leading < or > where the source
has a bound) and a verbatim copy of every source cell (source_literals_verbatim.csv), so no information in the
source cell is lost. No model is involved.

    python3 make_specs.py --raw LockboxC_Data/raw --out LockboxC_Data
"""
import argparse, csv, json, re, subprocess, xml.etree.ElementTree as ET
from pathlib import Path
import openpyxl

NUM = re.compile(r"^\s*([<>])?\s*(\d[\d,]*\.?\d*|\.\d+)")


def point(cell: str) -> str:
    """Point estimate of a source cell: number (commas kept), with the bound sign if there is one."""
    m = NUM.match(cell)
    if not m:
        raise ValueError(f"no number in {cell!r}")
    return (m.group(1) + " " if m.group(1) else "") + m.group(2)


def xml_table(path: Path, label: str):
    root = ET.parse(path).getroot()
    for tw in root.iter("table-wrap"):
        if "".join(tw.find("label").itertext()).strip() == label:
            return [["".join(c.itertext()).strip() for c in tr] for tr in tw.iter("tr")]
    raise KeyError(label)


def mologni(raw: Path):
    rows = xml_table(raw / "Mologni2015_ALK/PMC4467397_EuropePMC_fullTextXML.xml", "Table 2")
    head, data = rows[0], rows[1:]
    assert head == ["", "ASP3026", "AP26113", "alectinib", "crizotinib", "ceritinib", "PF-06463922"], head
    data = [r for r in data if not r[0].startswith("Parental")]          # the Ba/F3 parent without ALK is not a variant
    names = ["asp3026", "brigatinib", "alectinib", "crizotinib", "ceritinib", "lorlatinib"]
    spec = {
        "study": "Mologni2015_ALK", "kinase": "ALK",
        "source": {"citation": "Mologni et al. 2015, NPM/ALK mutants resistant to ASP3026 display variable sensitivity to alternative ALK inhibitors but succumb to the novel compound PF-06463922. Oncotarget",
                   "doi": "10.18632/oncotarget.3122", "pmcid": "PMC4467397",
                   "table": "Table 2: IC50 values (nM) of parental and NPM/ALK-transfected Ba/F3 cells treated with the indicated inhibitors",
                   "assay": "Ba/F3 cell proliferation; wild-type or mutant NPM/ALK", "licence": "CC BY"},
        "drugs": names, "modes": ["ATP-site"] * 6, "unit": "nM", "native_label": "WT", "site_rule": "first_position",
        "rows": [[r[0]] + [point(c) for c in r[1:]] for r in data],
        "note": "Source columns ASP3026, AP26113, alectinib, crizotinib, ceritinib, PF-06463922; AP26113 is brigatinib and PF-06463922 is lorlatinib. Cells are mean ± SD; the mean is used. All values exact. The 'Parental (+IL3)' row (Ba/F3 without ALK) is not a variant and is not used. C1156F/D1203N takes site 1156 (first-listed position)."}
    verb = [(r[0], d, c) for r in data for d, c in zip(names, r[1:])]
    return spec, verb


def nakazawa(raw: Path):
    rows = xml_table(raw / "Nakazawa2025_FLT3/PMC11974573_EuropePMC_fullTextXML.xml", "Table 1")
    assert rows[1] == ["Gilteritinib", "Quizartinib", "Midostaurin"], rows[1]
    data = [r for r in rows if len(r) == 5 and re.search(r"\(\d", r[2])]
    assert data[0][0] == "ITD" and len(data) == 32, (data[0][0], len(data))
    names = ["gilteritinib", "quizartinib", "midostaurin"]
    spec = {
        "study": "Nakazawa2025_FLT3", "kinase": "FLT3",
        "source": {"citation": "Nakazawa et al. 2025, Anti-Tumor Effects of Gilteritinib on FLT3 Mutations: Insights into Resistance. OncoTargets and Therapy",
                   "doi": "10.2147/OTT.S479519", "pmcid": "PMC11974573",
                   "table": "Table 1: Inhibitory effect of gilteritinib, quizartinib and midostaurin on the growth of Ba/F3 cells expressing mutated FLT3 (IC50 nM, 95% CI)",
                   "assay": "Ba/F3 cell growth; FLT3 mutants", "licence": "Dove Medical Press licence (CC BY-NC)"},
        "drugs": names, "modes": ["type I", "type II", "type I"], "unit": "nM", "native_label": "ITD", "site_rule": "first_position",
        "rows": [[r[0]] + [point(c) for c in r[2:]] for r in data],
        "note": "No wild-type row: the reference is FLT3-ITD, the first row of the table, and each variant is scaled by it. Cells are IC50 with 95% CI; the point estimate is used. All values exact. Binding-mode labels follow the standard type I (DFG-in) and type II (DFG-out) classification. Mixed names are kept as printed (D835L+K, I836L+D, F590G/Y591D, F590 D593delinsLY, E598/Y599del) and take the first-listed position."}
    verb = [(r[0], d, c) for r in data for d, c in zip(names, r[2:])]
    return spec, verb


def tang(raw: Path):
    ws = openpyxl.load_workbook(raw / "Tangpeerachaikul2025_ROS1/extracted/mct-25-0025_supplementary_table_s4_suppst4.xlsx", data_only=True).active
    rows = [list(r) for r in ws.iter_rows(values_only=True)]
    hdr = rows[5][:7]
    assert hdr == ["ROS1 mutation", "Crizotinib", "Entrectinib", "Lorlatinib", "Taletrectinib", "Repotrectinib", "Zidesamtinib"], hdr
    k = [i for i, r in enumerate(rows) if r[0] and str(r[0]).startswith("IC50 (nM) not adjusted")][0]
    block = [r for r in rows[k + 1:] if r[0]]
    assert len(block) == 29 and block[0][0] == "Wild-type (parental)", (len(block), block[0][0])
    names = [h.lower() for h in hdr[1:]]
    out_rows, verb = [], []
    for r in block:
        label = "WT" if r[0] == "Wild-type (parental)" else str(r[0]).strip()
        out_rows.append([label] + [point(str(c)) for c in r[1:7]])
        verb += [(str(r[0]).strip(), d, str(c).strip()) for d, c in zip(names, r[1:7])]
    spec = {
        "study": "Tangpeerachaikul2025_ROS1", "kinase": "ROS1",
        "source": {"citation": "Tangpeerachaikul et al. 2025, Zidesamtinib Selective Targeting of Diverse ROS1 Drug-Resistant Mutations. Molecular Cancer Therapeutics",
                   "doi": "10.1158/1535-7163.MCT-25-0025", "pmcid": "PMC12214885",
                   "table": "Supplementary Table S4, lower block: IC50 (nM) not adjusted for plasma protein binding, resistant Ba/F3 CD74-ROS1 clones from the ENU screen",
                   "assay": "Ba/F3 CD74-ROS1 clones, 3-day viability; geometric mean of 2 to 4 repeats", "licence": "CC BY-NC-ND 4.0"},
        "drugs": names, "modes": ["ATP-site"] * 6, "unit": "nM", "native_label": "WT", "site_rule": "first_position",
        "rows": out_rows,
        "note": "The 'Wild-type (parental)' row (Ba/F3 CD74-ROS1) is the reference and is renamed WT. The total (not protein-binding-adjusted) IC50 block is used; the unbound block is the same numbers rescaled by one factor per inhibitor, which cancels in the variant-to-reference ratio. Cells are geometric mean x/divide geometric SD (n); the geometric mean is used. All values exact. Clone I1934N/I1934S is one row and is one variant at site 1934."}
    return spec, verb


def lin(raw: Path):
    pdf = raw / "Lin2024_ALK/cd-24-0231_supplementary_figures_s1-s17_suppsf1.pdf"
    txt = subprocess.run(["pdftotext", "-f", "5", "-l", "5", "-layout", str(pdf), "-"], capture_output=True, text=True, check=True).stdout.split("\n")
    s = [i for i, l in enumerate(txt) if "Potency (IC50, nmol/L) in Cell Viability Assay" in l][0]
    e = [i for i, l in enumerate(txt) if l.strip().startswith("Supplementary Figure S4.")][0]
    drugs = ["Crizotinib", "Ceritinib", "Alectinib", "Brigatinib", "Ensartinib", "Lorlatinib", "Zotizalkib", "NVL-655"]
    assert all(d in " ".join(txt[s:s + 3]) for d in drugs), txt[s:s + 3]
    rows = []
    for l in txt[s:e]:
        m = re.match(r"^\s*Ba/F3\s+EML4-ALK v1\s+(\S+)\s+(.*)$", l)
        if not m:
            continue
        toks = re.findall(r"(ND|[<>]?\s*[0-9][0-9,]*\.?[0-9]*(?:\s*×/÷\s*[0-9.]+)?\s*\(n\s*=\s*\d+\))", m.group(2))
        assert len(toks) == 8, l
        rows.append(("WT" if m.group(1) == "—" else m.group(1), [re.sub(r"\s+", " ", t).strip() for t in toks]))
    assert len(rows) == 22 and rows[0][0] == "WT", (len(rows), rows[0][0])
    keep = [i for i, d in enumerate(drugs) if d != "Lorlatinib"]
    names = [drugs[i].lower() for i in keep]
    spec = {
        "study": "Lin2024_ALK", "kinase": "ALK",
        "source": {"citation": "Lin et al. 2024, NVL-655 Is a Selective and Brain-Penetrant Inhibitor of Diverse ALK-Mutant Oncoproteins, Including Lorlatinib-Resistant Compound Mutations. Cancer Discovery",
                   "doi": "10.1158/2159-8290.CD-24-0231", "pmcid": "PMC11609626",
                   "table": "Supplementary Figure S4 (table with selectable text, PDF page 5): potency in cell viability assay (IC50 nmol/L), Ba/F3 EML4-ALK v1 rows",
                   "assay": "Ba/F3 EML4-ALK variant 1 cell viability; geometric mean of n repeats", "licence": "CC BY-NC-ND 4.0"},
        "drugs": names, "modes": ["ATP-site"] * len(names), "unit": "nM", "native_label": "WT", "site_rule": "last_position",
        "rows": [[lab] + [point(toks[i]) for i in keep] for lab, toks in rows],
        "note": "Only the Ba/F3 EML4-ALK v1 rows are used (the only single cell system with at least 8 variants and every inhibitor measured). Lorlatinib is left out: its reference value is a bound (< 3.64), and build_lockbox_panel.py refuses to scale an inhibitor whose reference is censored. The other three bounds in the source (NVL-655 on G1202R, ceritinib on L1198F, alectinib on G1202R/L1196M) are kept as bounds. Cells are geometric mean x/divide SD (n); the geometric mean is used. Site rule: compound mutants share the G1202R or I1171N background, so the position of the added (last-listed) mutation is used."}
    verb = [(lab, drugs[i].lower(), toks[i]) for lab, toks in rows for i in range(8)]
    return spec, verb


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--raw", required=True)
    p.add_argument("--out", required=True)
    a = p.parse_args()
    raw, out = Path(a.raw), Path(a.out)
    (out / "_specs").mkdir(parents=True, exist_ok=True)
    for fn in (mologni, nakazawa, tang, lin):
        spec, verb = fn(raw)
        (out / "_specs" / f"{spec['study']}.json").write_text(json.dumps(spec, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        d = out / "_specs" / "verbatim"
        d.mkdir(exist_ok=True)
        with (d / f"{spec['study']}_source_literals_verbatim.csv").open("w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(["construct", "drug", "source_cell_verbatim"])
            w.writerows(verb)
        print(spec["study"], "rows:", len(spec["rows"]), "drugs:", len(spec["drugs"]), "verbatim cells:", len(verb))


if __name__ == "__main__":
    main()
