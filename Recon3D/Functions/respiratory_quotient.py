# respiratory_quotient.py	

def respiratory_quotient(FBA_solution):
    """Function to calculate the respiratory quotient (RQ).
    The RQ is the volume of carbon dioxide produced to that of oxygen consumed by an organism:

        RQ = CO2_produced (efflux) / O2_consumed (influx)

    In this case the RQ is calculated using the exchange reactions of carbon dioxide (EX_co2_e) and oxygen (EX_o2_e).
    Therefore, we have to make sure that the EX_co2_e flux is positive and the EX_o2_e flux is negative. 
    Otherwise, these values do not resemble efflux and influx, respectively.

    Parameters:
        FBA_solution (solution object): The solution of the FBA problem.    
    Returns:
        RQ (float): The ratio between moles of carbon dioxide used and moles of oxygen consumed.
    """ 
    o2_flux = FBA_solution.fluxes.EX_o2_e
    co2_flux = FBA_solution.fluxes.EX_co2_e

    if co2_flux < 0:
        return("The CO₂ flux is negative, please check the model.")
    elif o2_flux >= 0:
        return("The O₂ flux is positive or equal to zero, please check the model.")
    else: 
        RQ = co2_flux / abs(o2_flux)
        return(f"Respiratory quotient: {RQ:.3f}")