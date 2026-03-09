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
    1: "WT pFBA",
    2: "KO pFBA"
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
            if line == "" or line.startswith("---") or line.startswith("Reaction"):
                continue
            parts = line.split()
            if len(parts) >= 2:
                reaction_id = parts[0]
                try:
                    flux_value = float(parts[1])
                    fluxes[reaction_id] = flux_value
                except ValueError:
                    continue
    return fluxes

def is_viable(fluxes, threshold = 1e-6):
    missing_reactions = []
    for group, reactions in required_reactions.items():
        for rxn in reactions:
            if rxn not in fluxes:
                missing_reactions.append(rxn)
                continue
            flux = fluxes[rxn]
            if rxn == "SUCOAS1m":
                if flux > -threshold:
                    missing_reactions.append(f"{rxn} (not negative)")
            else:
                if abs(flux) < threshold:
                    missing_reactions.append(rxn)
    return len(missing_reactions) == 0, missing_reactions

def analyse_file(file_path):
    with open(file_path, encoding = "utf-8") as f:
        content = f.read()

    results = {"File_name": file_path.name}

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
        fluxes = extract_fluxes(wt_blocks[0])
        if not fluxes:
            results["WT pFBA"] = "Infeasible"
            results["WT pFBA_missing_reactions"] = None
        else:
            viable, missing = is_viable(fluxes)
            results["WT pFBA"] = "Viable" if viable else "Unsustainable"
            results["WT pFBA_missing_reactions"] = None if viable else ", ".join(missing)
    else:
        results["WT pFBA"] = None
        results["WT pFBA_missing_reactions"] = None

    if ko_blocks:
        fluxes = extract_fluxes(ko_blocks[0])
        if not fluxes:
            results["KO pFBA"] = "Infeasible"
            results["KO pFBA_missing_reactions"] = None
        else:
            viable, missing = is_viable(fluxes)
            results["KO pFBA"] = "Viable" if viable else "Unsustainable"
            results["KO pFBA_missing_reactions"] = None if viable else ", ".join(missing)
    else:
        results["KO pFBA"] = None
        results["KO pFBA_missing_reactions"] = None

    return results

def analyse_folder(folder_path = "Recon3D/Data/Results/Batch 1", output_filename = "viability_map.xlsx"):
    path = Path(folder_path)
    all_txt = list(path.glob("*.txt"))
    summary = [analyse_file(fp) for fp in all_txt]
    df = pd.DataFrame(summary)

    output_path = path / output_filename
    df.to_excel(output_path, index = False)
    print(f"Saved viability summary to: {output_path}")

# Run the analysis
if __name__ == "__main__":
    analyse_folder()