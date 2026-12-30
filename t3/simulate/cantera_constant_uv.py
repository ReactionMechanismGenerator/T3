"""
Cantera Simulator Adapter module
Used to run mechanism analysis with Cantera as an ideal gas in a batch reactor at constant V-U (adiabatic)
"""

import cantera as ct

from t3.common import SA_ATOL_ENERGY_ON, SA_ATOL_ENERGY_ON_MAY_CRAWL
from t3.simulate.cantera_base import CanteraBase
from t3.simulate.factory import register_simulate_adapter


class CanteraConstantUV(CanteraBase):
    """
    Simulates ideal gases in a batch reactor adiabatically at constant volume.
    """

    cantera_reactor_type = 'IdealGasReactor'
    default_sa_atol = SA_ATOL_ENERGY_ON
    sa_atol_may_crawl = SA_ATOL_ENERGY_ON_MAY_CRAWL
    energy_on = True
    supports_sa_check = True

    def create_reactor(self):
        """Create a constant-volume ideal gas reactor (adiabatic)."""
        return ct.IdealGasReactor(self.model, clone=False)


register_simulate_adapter("CanteraConstantUV", CanteraConstantUV)
