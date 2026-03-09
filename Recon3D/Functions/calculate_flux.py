# calculate_flux.py

def calculate_flux(medium, volume = 2e-3, gDW = 1.1016e-2, hours = 24):
    """Function to convert metabolite concentrations (mM) in the medium into exchange fluxes (mmol/[gDW*hr]).
    This function assumes that 1 gDW of cells is unable to consume the full concentration of a metabolite in the medium within 24 hours. 
    Hence, the maximum exchange flux can be calculated by multiplying the concentration by the volume, then dividing the result by the product of gDW and 24 hours:

        flux = concentration * volume / (gDW * 24 hours)

    Parameters:
        medium (dict): A dictionary containing metabolite concentrations in the medium (mM).
        volume (float): The volume of the medium in liters (default is 2e-3 L for 6-well plate).
        gDW (float): The dry weight of the cells in grams (default is 1.1016e-2 gDW for HEK293T cells in confluent 6-well plate).
        hours (int): The time period in hours over which the metabolite is assumed to be consumed (default is 24 hours).    
    Returns:
        medium_fluxes (dict): An updated medium dictionary that contains fluxes. 
    """ 

    medium_fluxes = {}
    for metabolite, concentration in medium.items():
        try: 
            flux = (concentration * volume) / (gDW * hours)
            medium_fluxes[metabolite] = flux
        except (TypeError, ValueError) as e:
            print(f"Error processing {metabolite}: {e}")

    return medium_fluxes