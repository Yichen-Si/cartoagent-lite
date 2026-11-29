"""home_check reference switch: 'section' is today's reference; 'remainder' = the bed's sections minus the bed itself."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from cartoagent_lite.home_check import theta_mass_table


def main():
    # two sections of 100 molecules; bed 0 fills 80 % of section 0 and holds all of program 1's mass there
    c = dict(beds=["L1"], bedtot=np.array([80.0]), bed_mass=np.array([[40.0, 40.0]]),
             sect_tot=np.array([100.0, 100.0]), sect_mass=np.array([[60.0, 40.0], [100.0, 0.0]]),
             bedtot_s=np.array([[80.0, 0.0]]), nhex_s=np.array([[8.0, 0.0]]))
    sec = theta_mass_table(c).set_index("factor").enrichment
    rem = theta_mass_table(c, "remainder").set_index("factor").enrichment
    assert abs(sec[1] - (40 / 80) / (40 / 100)) < 1e-9          # 1.25: capped by the bed filling its own section
    assert np.isnan(rem[1])     # none of program 1 outside the bed: no reference (the table writes nan for a zero reference)
    assert abs(rem[0] - (40 / 80) / (20 / 20)) < 1e-9             # program 0: 0.5 against the remainder's 1.0
    print("test_home_reference: ok")


if __name__ == "__main__":
    main()
