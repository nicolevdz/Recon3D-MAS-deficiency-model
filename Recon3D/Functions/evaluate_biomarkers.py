# evaluate_biomarkers.py

import pandas
import numpy as np
import cobra
from cobra import flux_analysis

def evaluate_biomarkers(WT_model, KO_model, biomarkers, simulation_method = "pFBA", physiological_objective = "BIOMASS_maintenance"):
    """
    Function to evaluate biomarkers in KO and WT models using reaction or metabolite fluxes.

    Parameters:
        KO_model (cobra.Model): The KO model.
        WT_model (cobra.Model): The WT model.
        biomarkers (list): List of biomarkers to evaluate.
        simulation_method (str): The simulation method to use (default is "pFBA").
        physiological_objective (str): The physiological objective to set before simulation (default is "BIOMASS_maintenance").

    Returns:
        dataframe (pandas.DataFrame): A dataframe containing the fluxes of the biomarkers in both models.
    """

    WT = WT_model.copy()
    KO = KO_model.copy()

    # Predefined experimental (in vitro/in vivo) changes (as in your MDH2 function)
    experimental_changes = [
        "increased",
        "increased",
        "increased",
        "decreased",
        "decreased",
        "increased",
        "increased",
        "increased",
        "increased"
    ]

    def solve(model):
        if physiological_objective not in model.reactions:
            raise ValueError(f"Objective '{physiological_objective}' not found in model.")
        model.objective = physiological_objective
        if simulation_method == "pFBA":
            return flux_analysis.pfba(model)
        elif simulation_method == "FBA":
            return model.optimize()
        elif simulation_method == "loopless_pFBA":
            return flux_analysis.loopless_pfba(model)
        elif simulation_method == "loopless_FBA":
            return flux_analysis.loopless_fba(model)
        else:
            raise ValueError(f"Unsupported simulation method: {simulation_method}")

    def classify_change(wt, ko):
        if abs(wt) < 1e-9:
            return "unchanged" if abs(ko) < 1e-9 else ("increased" if ko > 0 else "decreased")
        if wt < 0:
            pct = ((ko - wt) / abs(wt)) * -100
            if abs(pct) < 1e-8:
                return "unchanged"
            return "increased" if ko < wt else "decreased"
        else:
            pct = ((ko - wt) / abs(wt)) * 100
            if abs(pct) < 1e-8:
                return "unchanged"
            return "increased" if ko > wt else "decreased"
        
    created_WT = []
    created_KO = []
    biomarker_to_rxn = []  

    for biomarker in biomarkers:
        if biomarker["type"] != "M":
            biomarker_to_rxn.append(None)
            continue

        specimen = biomarker.get("specimen")
        met_id   = biomarker.get("metabolite_id")

        if specimen in ["blood", "intracellular"]:
            rxn_id = f"DM_{met_id}"
            if rxn_id not in WT.reactions:
                met_obj_WT = WT.metabolites.get_by_id(met_id)
                rxn_WT = WT.add_boundary(met_obj_WT, type = "demand", reaction_id = rxn_id)
                created_WT.append(rxn_WT)
            if rxn_id not in KO.reactions:
                met_obj_KO = KO.metabolites.get_by_id(met_id)
                rxn_KO = KO.add_boundary(met_obj_KO, type = "demand", reaction_id = rxn_id)
                created_KO.append(rxn_KO)
            biomarker_to_rxn.append(rxn_id)

        elif specimen == "urine":
            parts = met_id.rsplit("_", 1)
            met_e = f"{parts[0]}_e" if len(parts) == 2 else (met_id + "_e")
            rxn_id = f"EX_{met_e}"
            if rxn_id not in WT.reactions:
                met_obj_WT = WT.metabolites.get_by_id(met_e)
                rxn_WT = WT.add_boundary(met_obj_WT, type = "exchange", reaction_id = rxn_id)
                created_WT.append(rxn_WT)
            if rxn_id not in KO.reactions:
                met_obj_KO = KO.metabolites.get_by_id(met_e)
                rxn_KO = KO.add_boundary(met_obj_KO, type = "exchange", reaction_id = rxn_id)
                created_KO.append(rxn_KO)
            biomarker_to_rxn.append(rxn_id)

        else:
            biomarker_to_rxn.append(None)


    WT_solution = solve(WT)
    KO_solution = solve(KO)

    metabolite_rows, protein_rows = [], []
    correct_m, eval_m = 0, 0

    for idx, bm in enumerate(biomarkers):
        name = bm["name"]
        btype = bm["type"]
        experimental = experimental_changes[idx] if idx < len(experimental_changes) else None

        if btype == "M":
            rxn_id = biomarker_to_rxn[idx]
            if rxn_id is None or rxn_id not in WT.reactions or rxn_id not in KO.reactions:
                metabolite_rows.append({
                    "Biomarker": name,
                    "WT flux": np.nan, "KO flux": np.nan, "Change (%)": np.nan,
                    "In vitro/In vivo": experimental, "In silico": "N/A (no DM/EX)"
                })
                continue

            wt_flux = WT_solution.fluxes.get(rxn_id, 0.0)
            ko_flux = KO_solution.fluxes.get(rxn_id, 0.0)
            pct = np.nan if abs(wt_flux) < 1e-9 else ((ko_flux - wt_flux) / abs(wt_flux)) * 100.0
            direction = classify_change(wt_flux, ko_flux)

            if experimental in ("increased", "decreased", "unchanged"):
                eval_m += 1
                if direction == experimental:
                    correct_m += 1

            metabolite_rows.append({
                "Biomarker": name, "WT flux": wt_flux, "KO flux": ko_flux,
                "Change (%)": pct, "In vitro/In vivo": experimental, "In silico": direction
            })

        elif btype == "P":
            rxn_id = bm["reaction_id"]
            wt_flux = WT_solution.fluxes.get(rxn_id, 0.0)
            ko_flux = KO_solution.fluxes.get(rxn_id, 0.0)
            pct = np.nan if abs(wt_flux) < 1e-9 else ((ko_flux - wt_flux) / abs(wt_flux)) * 100.0
            direction = classify_change(wt_flux, ko_flux)

            protein_rows.append({
                "Biomarker": name, "WT flux": wt_flux, "KO flux": ko_flux,
                "Change (%)": pct, "In vitro/In vivo": experimental, "In silico": direction
            })

    if created_WT:
        WT.remove_reactions(created_WT)
    if created_KO:
        KO.remove_reactions(created_KO)

    def _round(df):
        if df.empty: return df
        if "WT flux" in df: df["WT flux"] = df["WT flux"].round(10)
        if "KO flux" in df: df["KO flux"] = df["KO flux"].round(10)
        if "Change (%)" in df: df["Change (%)"] = df["Change (%)"].round(2)
        return df

    df_m = _round(pandas.DataFrame(metabolite_rows))
    df_p = _round(pandas.DataFrame(protein_rows))

    if not df_m.empty:
        print("\n" + df_m.to_string(index = False, col_space = 25))
    if eval_m:
        print(f"\nPredictive capacity (metabolite markers): {100.0 * correct_m / eval_m:.2f}%")
    else:
        print("\nPredictive capacity (metabolite markers): N/A")
    if not df_p.empty:
        print("\n" + df_p.to_string(index = False, col_space = 25))


    return