import re
import pandas as pd
from pathlib import Path

from sympy import content

viability_map = pd.read_excel("Recon3D/Data/Results/Batch 1/viability_map.xlsx")
viability_map = viability_map.rename(columns = {"File_name": "File"})
viability_map["File"] = viability_map["File"].apply(lambda x: Path(x).name)
viability_map.set_index("File", inplace=True)

def extract_section(text, header):
    pattern = rf"{re.escape(header)}(.*?)(?:\n\d+\.\d|\n\d+\s|$)"
    match = re.search(pattern, text, re.DOTALL)
    return match.group(1).strip() if match else None

def infer_medium(file_name):
    if "_TM_" in file_name:
        return "True medium"
    elif "_IM_" in file_name:
        return "Infinite medium"
    elif "_TMFBS_" in file_name:
        return "True medium with FBS"
    return "Unknown"

def extract_values(section, labels):
    values = {label: "unavailable" for label in labels}
    if not section:
        return values

    block_pat = re.compile(
        r"ATP yield from source '([^']+)' under (aerobic|anaerobic) conditions:\s*"
        r"(?:([\d\.Ee\+\-]+) ATP\.|Could not be calculated[^\n]*\.)\s*"
        r"NADH efficiency:\s*"
        r"(?:([\d\.Ee\+\-]+) ATP per NADH molecule\.|Could not be calculated[^\n]*\.)\s*"
        r"FADH2 efficiency:\s*"
        r"(?:([\d\.Ee\+\-]+) ATP per FADH2 molecule\.|Could not be calculated[^\n]*\.)",
        re.DOTALL
    )

    blocks = []
    for m in block_pat.finditer(section):
        source, condition, atp_raw, nadh_raw, fadh_raw = m.groups()
        if source not in {"EX_glc__D_e", "EX_hdca_e"}:
            continue
        if atp_raw is None:
            continue
        try:
            atp_val = float(atp_raw)
        except ValueError:
            continue

        def to_float_or_unavailable(x):
            if x is None:
                return "unavailable"
            try:
                return float(x)
            except ValueError:
                return "unavailable"

        blocks.append({
            "source": source,
            "condition": condition,
            "ATP": atp_val,
            "NADH": to_float_or_unavailable(nadh_raw),
            "FADH2": to_float_or_unavailable(fadh_raw),
        })

    glc_aerobic = [b for b in blocks if b["source"] == "EX_glc__D_e" and b["condition"] == "aerobic"]
    glc_anaerobic = [b for b in blocks if b["source"] == "EX_glc__D_e" and b["condition"] == "anaerobic"]

    if glc_aerobic:
        b = glc_aerobic[0]
        values["ATP_glc_aerobic_1"] = b["ATP"]
        values["NADH_glc_aerobic_1"] = b["NADH"]
        values["FADH2_glc_aerobic_1"] = b["FADH2"]

    if glc_anaerobic:
        b = glc_anaerobic[0]
        values["ATP_glc_anaerobic_1"] = b["ATP"]
        values["NADH_glc_anaerobic_1"] = b["NADH"]
        values["FADH2_glc_anaerobic_1"] = b["FADH2"]

    hdca_blocks = [b for b in blocks if b["source"] == "EX_hdca_e" and b["condition"] == "aerobic"]
    atps4mi_failed = "palmitate condition with ATPS4mi as objective" in section

    if len(hdca_blocks) == 1:
        b = hdca_blocks[0]
        if atps4mi_failed:
            # Only ATPM worked
            values["ATP_hdca_2"] = b["ATP"]
            values["NADH_hdca_2"] = b["NADH"]
            values["FADH2_hdca_2"] = b["FADH2"]
        else:
            # Only ATPS4mi worked
            values["ATP_hdca_1"] = b["ATP"]
            values["NADH_hdca_1"] = b["NADH"]
            values["FADH2_hdca_1"] = b["FADH2"]
    elif len(hdca_blocks) >= 2:
        # First = ATPS4mi = _1, Second = ATPM = _2
        b1 = hdca_blocks[0]
        b2 = hdca_blocks[1]
        values["ATP_hdca_1"] = b1["ATP"]
        values["NADH_hdca_1"] = b1["NADH"]
        values["FADH2_hdca_1"] = b1["FADH2"]
        values["ATP_hdca_2"] = b2["ATP"]
        values["NADH_hdca_2"] = b2["NADH"]
        values["FADH2_hdca_2"] = b2["FADH2"]

    return values

def extract_atp_and_arginine_info(text, model_type):
    labels = [
        "ATP_glc_aerobic_1", "NADH_glc_aerobic_1", "FADH2_glc_aerobic_1",
        "ATP_glc_anaerobic_1", "NADH_glc_anaerobic_1", "FADH2_glc_anaerobic_1",
        "ATP_hdca_1", "NADH_hdca_1", "FADH2_hdca_1",
        "ATP_hdca_2", "NADH_hdca_2", "FADH2_hdca_2"
    ]

    if model_type == "WT pFBA":
        atp = extract_section(text, "1.4. Calculate ATP yield for the unconstrained WT model under different conditions and sources.")
        arg = extract_section(text, "1.3. Testing arginine synthesis in the unconstrained WT model")
    elif model_type == "KO pFBA":
        atp = extract_section(text, "2.4. Calculate ATP yield for the unconstrained KO model under different conditions and sources.")
        arg = extract_section(text, "2.3. Testing arginine synthesis in the unconstrained KO model")
    else:
        return ({label: "unavailable" for label in labels}, "unavailable", "unavailable")

    atp_data = extract_values(atp, labels)

    flux_match = re.search(r"Arginine synthesis flux: ([\d\.Ee\-\+]+)", arg or "")
    bounds_match = re.search(
        r"Arginine synthesis bounds: \(([\d\.\-Ee\+]+), (?:np\.float64\()?([\d\.\-Ee\+]+)\)?\)",
        arg or ""
    )

    arg_flux = float(flux_match.group(1)) if flux_match else "unavailable"
    arg_bounds = f"({bounds_match.group(1)}, {bounds_match.group(2)})" if bounds_match else "unavailable"

    return atp_data, arg_flux, arg_bounds

def analyse_file(file_path):
    with open(file_path, encoding="utf-8") as f:
        content = f.read()

    file_name = Path(file_path).name
    medium = infer_medium(file_name)
    results = []

    for model_label, block_number in [("WT pFBA", 1), ("KO pFBA", 2)]:
        block_match = re.search(
            rf"{block_number}\.\s*Running pFBA for the unconstrained {model_label[:2]} model(.*?)(?=\n\d+\.\s*Running|\Z)",
            content, re.DOTALL
        )
        if block_match:
            viability = viability_map.loc[file_name, model_label] if file_name in viability_map.index else "unavailable"
            block = block_match.group(1)

            rq_match = re.search(r"Respiratory quotient:\s*([\d.]+)", block)
            rq = float(rq_match.group(1)) if rq_match else "unavailable"
            rq_in_range = (0.5 <= rq <= 1.0) if isinstance(rq, float) else "unavailable"

            atp_data, arg_flux, arg_bounds = extract_atp_and_arginine_info(content, model_label)

            row = {
                "File": file_name,
                "Medium": medium,
                "Model": model_label,
                "Viability": viability,
                "Respiratory Quotient": rq,
                "RQ_in_range_0.5_1.0": rq_in_range,
                "Arginine flux": arg_flux,
                "Arginine bounds": arg_bounds,
            }
            row.update(atp_data)
            results.append(row)

    return results

def analyse_all(folder = "Recon3D/Data/Results/Batch 1", output = "RQ_all_models.csv"):
    folder = Path(folder)
    txt_files = list(folder.rglob("*.txt"))

    all_data = []
    for file in txt_files:
        all_data.extend(analyse_file(file))

    df = pd.DataFrame(all_data)
    df.to_csv(folder / output, index=False)
    print(f"Saved {len(df)} entries to {folder / output}")


if __name__ == "__main__":
    analyse_all()