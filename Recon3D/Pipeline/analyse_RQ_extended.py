import re
import pandas as pd
from pathlib import Path

viability_map = pd.read_excel("Recon3D/Data/Results/Batch 1/viability_map.xlsx")
viability_map = viability_map.rename(columns={"File_name": "File"})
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
    if not section:
        return {label: "unavailable" for label in labels}

    patterns = {
        "ATP_glc_aerobic": r"ATP yield from source 'EX_glc__D_e' under aerobic conditions: ([\d\.Ee\+\-]+)",
        "NADH_glc_aerobic": r"NADH efficiency: ([\d\.Ee\+\-]+) ATP per NADH molecule",
        "FADH2_glc_aerobic": r"FADH2 efficiency: ([\d\.Ee\+\-]+) ATP per FADH2 molecule",
        "ATP_glc_anaerobic": r"ATP yield from source 'EX_glc__D_e' under anaerobic conditions: ([\d\.Ee\+\-]+)",
        "NADH_glc_anaerobic": r"NADH efficiency: ([\d\.Ee\+\-]+) ATP per NADH molecule",
        "FADH2_glc_anaerobic": r"FADH2 efficiency: ([\d\.Ee\+\-]+) ATP per FADH2 molecule",
        "ATP_hdca": r"ATP yield from source 'EX_hdca_e' under aerobic conditions: ([\d\.Ee\+\-]+)",
        "NADH_hdca": r"NADH efficiency: ([\d\.Ee\+\-]+) ATP per NADH molecule",
        "FADH2_hdca": r"FADH2 efficiency: ([\d\.Ee\+\-]+) ATP per FADH2 molecule"
    }

    extracted = {
        key: re.findall(patterns[key], section) for key in patterns
    }

    values = {}
    for label in labels:
        match = re.match(r"(ATP|NADH|FADH2)_(glc_aerobic|glc_anaerobic|hdca)_(\d+)", label)
        if match:
            kind, condition, index = match.groups()
            key = f"{kind}_{condition}"
            idx = int(index) - 1
            values[label] = float(extracted[key][idx]) if idx < len(extracted[key]) else "unavailable"
        else:
            values[label] = "unavailable"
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
    bounds_match = re.search(r"Arginine synthesis bounds: \(([\d\.\-Ee\+]+), (?:np\.float64\()?([\d\.\-Ee\+]+)\)?\)", arg or "")
    
    arg_flux = float(flux_match.group(1)) if flux_match else "unavailable"
    arg_bounds = f"({bounds_match.group(1)}, {bounds_match.group(2)})" if bounds_match else "unavailable"

    return atp_data, arg_flux, arg_bounds

def analyse_file(file_path):
    with open(file_path, encoding = "utf-8") as f:
        content = f.read()

    file_name = Path(file_path).name
    medium = infer_medium(file_name)
    results = []

    wt_match = re.search(
        r"\d+\.\s*Running pFBA for the unconstrained WT model(.*?)(?=\n\d+\.\s*Running|\Z)",
        content,
        re.DOTALL
    )
    ko_match = re.search(
        r"\d+\.\s*Running pFBA for the unconstrained KO model(.*?)(?=\n\d+\.\s*Running|\Z)",
        content,
        re.DOTALL
    )

    wt_blocks = [wt_match.group(1)] if wt_match else []
    ko_blocks = [ko_match.group(1)] if ko_match else []

    if wt_blocks:
        block = wt_blocks[0]

        try:
            viability = viability_map.loc[file_name, "WT pFBA"]
        except KeyError:
            viability = None

        if viability == "Viable":
            rq_match = re.search(r"Respiratory quotient:\s*([\d.]+)", block)
            if rq_match:
                rq = float(rq_match.group(1))
                if 0.5 <= rq <= 1.0:
                    atp_data, arg_flux, arg_bounds = extract_atp_and_arginine_info(
                        block, "WT pFBA"
                    )

                    row = {
                        "File": file_name,
                        "Medium": medium,
                        "Model": "WT pFBA",
                        "Respiratory Quotient": rq,
                        "Arginine flux": arg_flux,
                        "Arginine bounds": arg_bounds,
                    }
                    row.update(atp_data)
                    results.append(row)

    if ko_blocks:
        block = ko_blocks[0]

        try:
            viability = viability_map.loc[file_name, "KO pFBA"]
        except KeyError:
            viability = None

        if viability == "Viable":
            rq_match = re.search(r"Respiratory quotient:\s*([\d.]+)", block)
            if rq_match:
                rq = float(rq_match.group(1))
                if 0.5 <= rq <= 1.0:
                    atp_data, arg_flux, arg_bounds = extract_atp_and_arginine_info(
                        block, "KO pFBA"
                    )

                    row = {
                        "File": file_name,
                        "Medium": medium,
                        "Model": "KO pFBA",
                        "Respiratory Quotient": rq,
                        "Arginine flux": arg_flux,
                        "Arginine bounds": arg_bounds,
                    }
                    row.update(atp_data)
                    results.append(row)

    return results

def analyse_all(folder="Recon3D/Data/Results/Batch 1", output="RQ_viable_models.csv"):
    folder = Path(folder)
    txt_files = list(folder.rglob("*.txt"))

    all_data = []
    for file in txt_files:
        all_data.extend(analyse_file(file))

    df = pd.DataFrame(all_data)
    df.to_csv(folder / output, index=False)
    print(f"Saved {len(df)} viable RQ-matching entries to {folder / output}")

if __name__ == "__main__":
    analyse_all()