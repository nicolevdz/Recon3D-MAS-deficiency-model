import re
import pandas as pd
from pathlib import Path

# Define the required reactions (excluding ICDHym, SUCOASm and FADH2ETC)
required_reactions = {
    "Glycolysis": ["HEX1", "PGI", "PFK", "FBA", "TPI", "GAPD", "PGK", "PGM", "ENO", "PYK"],
    "MAS": ["MDH", "MDHm", "AKGMALtm", "ASPGLUm", "ASPTA", "ASPTAm"],
    "TCA": ["PDHm", "PCm", "CSm", "ACONTm", "ICDHxm", "AKGDm", "SUCOAS1m", "SUCD1m", "FUMm", "MDHm"],
    "OxPhos": ["NADH2_u10mi", "CYOR_u10mi", "CYOOm2i", "ATPS4mi"]
}

model_column_map = {
    1: "Uncon_pFBA_WT",
    2: "Omics_const_pFBA_WT",
    3: "Omics_const_loopless_FBA_WT"
}

def extract_fluxes(section_text):
    fluxes = {}
    in_pathway = False
    for line in section_text.splitlines():
        line = line.strip()
        if line.startswith("Pathway:"):
            in_pathway = True
            continue
        if in_pathway:
            if not line or line.startswith("---") or line.startswith("Reaction"):
                continue
            parts = line.split()
            if len(parts) >= 2:
                rxn = parts[0]
                try:
                    val = float(parts[1])
                    fluxes[rxn] = val
                except ValueError:
                    continue
    return fluxes

def is_viable(fluxes, threshold=1e-6):
    for group, reactions in required_reactions.items():
        for rxn in reactions:
            if rxn not in fluxes:
                return False

            flux = fluxes[rxn]

            if rxn == "SUCOAS1m":
                if flux >= -threshold:
                    return False
            else:
                if abs(flux) < threshold:
                    return False

    return True

def extract_respiratory_quotient(text):
    match = re.search(r"Respiratory quotient:\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)", text)
    return float(match.group(1)) if match else None

def analyse_file(file_path):
    with open(file_path, encoding = "utf-8") as f:
        content = f.read()

    results = []
    wt_blocks = re.findall(
        r"\d+\.\s*Running .*?WT model(.*?)(?=\d+\.\s*Running .*?(?:WT|KO) model|\Z)",
        content,
        re.DOTALL
    )

    for model_num, block in enumerate(wt_blocks, start=1):
        if model_num not in model_column_map:
            continue

        model_label = model_column_map[model_num]
        fluxes = extract_fluxes(block)

        if fluxes and is_viable(fluxes):
            rq = extract_respiratory_quotient(block)
            results.append({
                "File": file_path.name,
                "Model": model_label,
                "Respiratory Quotient": rq
            })

    return results

def analyse_respiratory_quotients(folder_path = "Recon3D/Data/Results/Batch 1", output_filename = "RQ_summary.csv"):
    path = Path(folder_path)
    all_txt = list(path.glob("*.txt"))

    summary = []
    for file_path in all_txt:
        summary.extend(analyse_file(file_path))

    df = pd.DataFrame(summary)
    output_path = path / output_filename
    df.to_csv(output_path, index=False)
    print(f"Saved respiratory quotient summary to: {output_path}")

if __name__ == "__main__":
    analyse_respiratory_quotients()