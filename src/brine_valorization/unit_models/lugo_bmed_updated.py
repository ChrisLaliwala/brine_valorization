#################################################################################
# Bipolar membrane electrodialysis (BMED) stack model: physically consistent
# update of the Lugo et al. (2026) replica (lugo_bmed.py), J. Membr. Sci. 742,
# 125113.
#
# Changes from the replica (documentation/lugo_bmed_updated.md):
#   1. Monopolar-membrane ion fluxes are Nernst-Planck with a constant
#      internal field (Goldman), one field per membrane solved from
#      F sum z_j J_j = i. Fluxes are single-valued (ions conserved), carry
#      exactly the current (channels stay electroneutral), and include the
#      diffusion potential.
#   2. Donnan-Manning equilibrium (Kitto & Kamcev 2022) with Pitzer solution
#      activities (pitzer.py); ideal multi-ion Donnan as an option.
#   3. Manning-Meares diffusivities of all ions in the AEM/CEM (Kamcev et
#      al. 2018 Eqs 16-17), so the H+ leakage through the AEM is predicted
#      (xi_H+ = 1); Lugo's exp(-O z^2) for all ions as an option.
#   4. The IEM voltage is the sum of the two Donnan potentials and the
#      internal drop, replacing R_m i + (2 alpha - 1) RT/F ln(C2/C1).
#   5. BPM salt leakage and water fluxes are single-valued.
#   6. Ion fluxes and conductances on the swollen-membrane concentration
#      basis (theta_w times the sorbed-water Donnan concentrations; Kamcev et
#      al. 2018 SI S1), with alpha fitted to the manufacturer resistances,
#      and a recalibrated BPM transition thickness and electrode voltage
#      (documentation Sections 3.4, 3.10 and 3.11).
# Everything else (properties, BPM, DBL, temperature dependence) is as in
# lugo_bmed.py.
#################################################################################
"""
Steady-state 1D BMED stack model, electroneutral update of the Lugo et al.
(2026) replica.

Stack layout (one triplet, anode on the left)::

    ... | AEM | salt | CEM | base | BPM [AEL | CEL] | acid | AEM | ...

Three ``ControlVolume1DBlock`` channels (``salt``, ``acid``, ``base``) share one
flow-path length. Each channel's material balance receives the membrane fluxes
through ``mass_transfer_term`` (mol s^-1 per m of flow path):

    mass_transfer_term = (net flux into channel) * cell_width * num_triplets
                         + recombination extent (optional)

Constant-current mode with a uniform current density along the flow path.
"""

from enum import Enum
import math

from pyomo.environ import (
    Set,
    Var,
    Param,
    Expression,
    Constraint,
    check_optimal_termination,
    exp,
    log,
    sqrt,
    value,
    units as pyunits,
)
from pyomo.common.config import ConfigBlock, ConfigValue, In, Bool

from idaes.core import (
    declare_process_block_class,
    MaterialBalanceType,
    EnergyBalanceType,
    MomentumBalanceType,
    UnitModelBlockData,
    useDefault,
)
from idaes.core.util.config import is_physical_parameter_block
from idaes.core.util.tables import create_stream_table_dataframe
from idaes.core.util.constants import Constants
from idaes.core.util.exceptions import ConfigurationError, InitializationError
import idaes.core.util.scaling as iscale
import idaes.logger as idaeslog

from watertap.core import ControlVolume1DBlock, InitializationMixin
from watertap.core.solvers import get_solver

from brine_valorization.unit_models import pitzer
from brine_valorization.unit_models.lugo_bmed import (
    MCCLESKEY_COEFFS,
    mccleskey_conductivity,
    smooth_max,
    smooth_min,
    _trapezoid_weights,
)

__author__ = "brine_valorization"

_log = idaeslog.getLogger(__name__)


class BPMSaltSplit(Enum):
    """How the BPM salt-leakage current splits between Na+ and Cl-.

    Both options give one flux per ion through the BPM (base to acid)."""

    selectivity = 0  # like-charge selectivity (Ledingham), D*C weights
    fixed = 1  # fixed fraction ``bpm_na_fraction``


_IONS = ("Na_+", "Cl_-", "H_+", "OH_-")
_CATIONS = ("Na_+", "H_+")
_ANIONS = ("Cl_-", "OH_-")
_CHARGE = {"Na_+": 1, "Cl_-": -1, "H_+": 1, "OH_-": -1}
_CHANNELS = ("salt", "acid", "base")
_MONOPOLAR = ("AEM", "CEM")
_BPM_LAYERS = ("AEL", "CEL")
_MEMBRANES = _MONOPOLAR + _BPM_LAYERS
# Channel on the anode side / cathode side of each monopolar membrane
_ANODE_SIDE = {"AEM": "acid", "CEM": "salt"}
_CATHODE_SIDE = {"AEM": "salt", "CEM": "base"}
# Channel each BPM layer faces
_LAYER_FACE = {"AEL": "base", "CEL": "acid"}
def _co_ions(m):
    return _CATIONS if m in ("AEM", "AEL") else _ANIONS


# Square-lattice representation counts r2(n) for 0 < n <= 30, for the
# Manning function A(1; X/xi) = sum_{(m1,m2) != 0} [pi (m1^2 + m2^2) + s]^-2,
# s = 1 + 2 xi / X (Kamcev et al. 2018 Eq 13); the tail beyond n = 30 is
# replaced by its integral 1/(pi (30.5) + s). Error < 2e-4 for s >= 1.
_R2 = ((1, 4), (2, 4), (4, 4), (5, 8), (8, 4), (9, 4), (10, 8), (13, 8), (16, 4),
       (17, 8), (18, 4), (20, 8), (25, 12), (26, 8), (29, 8))


def _manning_A(s):
    return sum(c / (math.pi * n + s) ** 2 for n, c in _R2) + 1 / (math.pi * 30.5 + s)


_FACES = (
    ("AEM", "acid"),
    ("AEM", "salt"),
    ("CEM", "salt"),
    ("CEM", "base"),
    ("AEL", "base"),
    ("CEL", "acid"),
)
_DEPLETING_FACES = (("AEM", "salt"), ("CEM", "salt"))
_GL_NODES = (
    0.5 * (1 - 0.906179845938664),
    0.5 * (1 - 0.538469310105683),
    0.5,
    0.5 * (1 + 0.538469310105683),
    0.5 * (1 + 0.906179845938664),
)
_GL_WEIGHTS = (
    0.5 * 0.236926885056189,
    0.5 * 0.478628670499366,
    0.5 * 0.568888888888889,
    0.5 * 0.478628670499366,
    0.5 * 0.236926885056189,
)
# Offset that keeps the Goldman factor y/(1 - exp(-y)) finite at y = 0. The
# membranes always carry the stack current, so |psi| >> 1e-6.
_GOLDMAN_OFFSET = 1e-6


def _goldman(y):
    """y / (1 - exp(-y)), the constant-field flux factor (-> 1 as y -> 0)."""
    y = y + _GOLDMAN_OFFSET
    return y / (1 - exp(-y))


@declare_process_block_class("LugoBMEDUpdated")
class LugoBMEDUpdatedData(InitializationMixin, UnitModelBlockData):
    """
    1D BMED stack model, electroneutral update of the Lugo et al. (2026)
    replica, constant-current operation.
    """

    CONFIG = ConfigBlock()
    CONFIG.declare(
        "dynamic",
        ConfigValue(
            domain=In([False]),
            default=False,
            description="Dynamic model flag - must be False",
        ),
    )
    CONFIG.declare(
        "has_holdup",
        ConfigValue(
            default=False,
            domain=In([False]),
            description="Holdup construction flag - must be False",
        ),
    )
    CONFIG.declare(
        "property_package",
        ConfigValue(
            default=useDefault,
            domain=is_physical_parameter_block,
            description="Property package (MCAS) used for all three channels",
        ),
    )
    CONFIG.declare(
        "property_package_args",
        ConfigBlock(
            implicit=True,
            description="Arguments for constructing the property package",
        ),
    )
    CONFIG.declare(
        "material_balance_type",
        ConfigValue(
            default=MaterialBalanceType.componentTotal,
            domain=In(MaterialBalanceType),
            description="Material balance construction flag",
        ),
    )
    CONFIG.declare(
        "transformation_method",
        ConfigValue(
            default="dae.finite_difference",
            description="DAE transformation method",
        ),
    )
    CONFIG.declare(
        "transformation_scheme",
        ConfigValue(
            default="BACKWARD",
            description="DAE transformation scheme",
        ),
    )
    CONFIG.declare(
        "finite_elements",
        ConfigValue(
            default=10,
            domain=int,
            description="Number of finite elements along the flow path "
            "(1 gives the lumped form)",
        ),
    )
    CONFIG.declare(
        "collocation_points",
        ConfigValue(
            default=3,
            domain=int,
            description="Collocation points per element (collocation only)",
        ),
    )
    CONFIG.declare(
        "has_recombination",
        ConfigValue(
            default=True,
            domain=Bool,
            description="H+ + OH- -> H2O as instantaneous equilibrium (D12)",
        ),
    )
    CONFIG.declare(
        "has_diffusion_boundary_layer",
        ConfigValue(
            default=True,
            domain=Bool,
            description="Include the DBL resistances of Lugo Eq 9 (D18)",
        ),
    )
    CONFIG.declare(
        "has_bpm_salt_leakage",
        ConfigValue(
            default=True,
            domain=Bool,
            description="BPM salt leakage from the limiting current (D8)",
        ),
    )
    CONFIG.declare(
        "bpm_salt_split",
        ConfigValue(
            default=BPMSaltSplit.selectivity,
            domain=In(BPMSaltSplit),
            description="Na+/Cl- split of the BPM salt-leakage current",
        ),
    )
    CONFIG.declare(
        "has_bpm_transition_resistance",
        ConfigValue(
            default=True,
            domain=Bool,
            description="Add the resistance of the BPM transition layer "
            "(Strathmann et al. 1997 Eqs 1-5; Lugo Section 2.2.4)",
        ),
    )

    CONFIG.declare(
        "has_temperature_dependence",
        ConfigValue(
            default=True,
            domain=Bool,
            description="Scale the 25 C solution diffusivities, the kinematic "
            "viscosity and the ERS conductivity with temperature (Lugo 2.2.1)",
            doc="D(T) = D(25 C) (T/T_ref) eta_w(T_ref)/eta_w(T) (Stokes-Einstein), "
            "nu(T) = nu(25 C) eta_w(T)/eta_w(T_ref), with the water viscosity "
            "of Laliberte (2009) Eq 6.",
        ),
    )

    CONFIG.declare(
        "has_kw_temperature_dependence",
        ConfigValue(
            default=False,
            domain=Bool,
            description="Evaluate the water ionization constant K_w at the "
            "stack temperature (Harned & Robinson 1940) instead of 1e-14 M2",
            doc="pK_w = 4470.99/T - 6.0875 + 0.01706 T (T in K): 13.995 at "
            "25 C, 13.68 at 35 C. Used in the water equilibrium, the BPM "
            "transition-layer resistance and the BPM potential.",
        ),
    )

    CONFIG.declare(
        "has_nonideal_donnan",
        ConfigValue(
            default=True,
            domain=Bool,
            description="Donnan-Manning sorption: Pitzer activity coefficients "
            "in the channels, Manning counter-ion condensation in the membranes",
            doc="Kitto & Kamcev (2022) Eqs 16-20; solution gamma from pitzer.py "
            "(PHREEQC pitzer.dat).",
        ),
    )
    CONFIG.declare(
        "membrane_diffusivity_model",
        ConfigValue(
            default="kamcev",
            domain=In(["lugo", "kamcev"]),
            description="Ion diffusivities in every membrane phase (AEM, CEM "
            "and both BPM layers), for counter-ions and co-ions alike",
            doc="'lugo': Mackie-Meares tortuosity x exp(-O z^2) (Lugo Eqs 1-2, "
            "Fan et al. 2022), O set by the relative permittivity. 'kamcev': "
            "Manning-Meares, Kamcev et al. (2018) Eq 16 (counter-ions, with "
            "the condensed-counter-ion mobility factor alpha) and Eq 17 "
            "(co-ions); the relative permittivity is then unused. The "
            "calibrated BPM transition thickness (4.5 nm) and electrode "
            "voltage fit both (lugo_bmed_updated.md Section 3.10).",
        ),
    )

    CONFIG.declare(
        "has_activity_potentials",
        ConfigValue(
            default=None,
            domain=In([None, True, False]),
            description="Solution activities (Pitzer) instead of concentrations "
            "in the Donnan potentials and the BPM potential; needs "
            "has_nonideal_donnan. None (default): same as has_nonideal_donnan",
            doc="Donnan: ln lambda = ln(X (1 + r) / a_ct); BPM: "
            "E = (RT/F) ln(a_H,acid a_OH,base / K_w).",
        ),
    )

    # ------------------------------------------------------------------
    def build(self):
        super().build()
        if self.config.has_activity_potentials is None:
            self.config.has_activity_potentials = self.config.has_nonideal_donnan
        if self.config.has_activity_potentials and not self.config.has_nonideal_donnan:
            raise ConfigurationError(
                "has_activity_potentials needs has_nonideal_donnan (the Pitzer "
                "activity coefficients)"
            )

        pkg = self.config.property_package
        missing = [j for j in _IONS if j not in pkg.component_list]
        if missing or "H2O" not in pkg.component_list:
            raise ConfigurationError(
                f"LugoBMEDUpdated needs components H2O, {', '.join(_IONS)} in the "
                f"property package; missing: {missing}"
            )
        extra = [
            j for j in pkg.solute_set if j not in _IONS
        ]
        if extra:
            raise ConfigurationError(
                f"LugoBMEDUpdated supports only {_IONS}; found extra solutes {extra}"
            )

        self.ion_set = Set(initialize=_IONS)
        self.cation_set = Set(initialize=_CATIONS)
        self.anion_set = Set(initialize=_ANIONS)
        self.channel_set = Set(initialize=_CHANNELS)
        self.membrane_set = Set(initialize=_MEMBRANES)
        self.monopolar_set = Set(initialize=_MONOPOLAR)
        self.bpm_layer_set = Set(initialize=_BPM_LAYERS)
        self.face_set = Set(initialize=_FACES, dimen=2)

        # ---------------- geometry ----------------
        self.cell_length = Var(
            initialize=0.551,
            bounds=(1e-3, 1e2),
            units=pyunits.m,
            doc="Flow-path length L (L * b = effective membrane area)",
        )
        self.cell_width = Var(
            initialize=0.0376,
            bounds=(1e-4, 1e2),
            units=pyunits.m,
            doc="Flow-path width b",
        )
        self.num_triplets = Var(
            initialize=5,
            bounds=(1, 1e5),
            units=pyunits.dimensionless,
            doc="Number of triplets N_Tr",
        )
        self.spacer_thickness = Var(
            initialize=7.6e-4,
            bounds=(1e-5, 1e-2),
            units=pyunits.m,
            doc="Spacer (channel) thickness delta",
        )
        self.spacer_porosity = Var(
            initialize=0.897,
            bounds=(0.01, 1),
            units=pyunits.dimensionless,
            doc="Spacer porosity",
        )
        self.shadow_factor = Var(
            initialize=1.55,
            bounds=(1, 10),
            units=pyunits.dimensionless,
            doc="Spacer shadow factor beta",
        )
        self.hydraulic_diameter = Var(
            initialize=2 * 7.6e-4,
            bounds=(1e-6, 1e-1),
            units=pyunits.m,
            doc="Channel hydraulic diameter d_h (default 2*delta, 5.7)",
        )

        # ---------------- control volumes ----------------
        for ch in _CHANNELS:
            cv = ControlVolume1DBlock(
                dynamic=False,
                has_holdup=False,
                property_package=pkg,
                property_package_args=self.config.property_package_args,
                transformation_method=self.config.transformation_method,
                transformation_scheme=self.config.transformation_scheme,
                finite_elements=self.config.finite_elements,
                collocation_points=self.config.collocation_points,
            )
            setattr(self, ch, cv)
            cv.add_geometry(length_var=self.cell_length)
            cv.add_state_blocks(has_phase_equilibrium=False)
            cv.add_material_balances(
                balance_type=self.config.material_balance_type,
                has_mass_transfer=True,
            )
            cv.add_energy_balances(
                balance_type=EnergyBalanceType.none, has_enthalpy_transfer=False
            )
            cv.add_isothermal_assumption()
            cv.add_momentum_balances(
                balance_type=MomentumBalanceType.pressureTotal,
                has_pressure_change=False,
            )
            cv.apply_transformation()
            self.add_inlet_port(name=f"inlet_{ch}", block=cv)
            self.add_outlet_port(name=f"outlet_{ch}", block=cv)

        time = self.flowsheet().time
        xdom = self.salt.length_domain
        self._x_first = xdom.first()
        cvs = {ch: getattr(self, ch) for ch in _CHANNELS}

        # ---------------- constants and parameters ----------------
        F = Constants.faraday_constant
        R = Constants.gas_constant

        self.diffusivity_solution = Param(
            self.ion_set,
            initialize={
                "Na_+": 1.33e-9,
                "Cl_-": 2.03e-9,
                "H_+": 9.31e-9,
                "OH_-": 5.27e-9,
            },
            mutable=True,
            units=pyunits.m**2 / pyunits.s,
            doc="Ion diffusivity in solution, infinite dilution (5.1)",
        )
        self.charge = Param(
            self.ion_set,
            initialize=_CHARGE,
            units=pyunits.dimensionless,
            doc="Ion charge number",
        )
        self.hydration_number = Param(
            self.ion_set,
            # Culcasi et al. 2020 Eq 16 (Lugo ref [21]): 1 for H+ and OH-,
            # 6 for Na+ and 8 for Cl- (from Han et al. 2015). Lugo-replica
            # default; D17's Marcus 2015 values were Na 2.9, Cl 1.7, H 2.6,
            # OH 2.3 (validation doc, replica screen).
            initialize={"Na_+": 6, "Cl_-": 8, "H_+": 1, "OH_-": 1},
            mutable=True,
            units=pyunits.dimensionless,
            doc="Hydration numbers (Culcasi 2020, Lugo ref [21])",
        )
        self.diffusivity_water = Param(
            initialize=2.299e-9,
            mutable=True,
            units=pyunits.m**2 / pyunits.s,
            doc="Self-diffusion coefficient of water (Mills 1973)",
        )
        self.dens_water = Param(
            initialize=1000,
            mutable=True,
            units=pyunits.kg / pyunits.m**3,
            doc="Water density",
        )
        self.mw_water = Param(
            initialize=18.015e-3,
            mutable=True,
            units=pyunits.kg / pyunits.mol,
            doc="Water molar mass",
        )
        self.water_ionization_constant = Param(
            initialize=1e-8,
            mutable=True,
            units=pyunits.mol**2 / pyunits.m**6,
            doc="K_w",
        )
        self.obstruction_theta = Param(
            initialize=5.48,
            mutable=True,
            units=pyunits.dimensionless,
            doc="theta in Lugo Eq 2",
        )
        self.osmotic_coefficient = Param(
            initialize=1.0,
            mutable=True,
            units=pyunits.dimensionless,
            doc="Osmotic coefficient phi (D7)",
        )
        self.kinematic_viscosity = Param(
            initialize=0.91e-6,
            mutable=True,
            units=pyunits.m**2 / pyunits.s,
            doc="Kinematic viscosity of the channel solutions",
        )
        self.diffusivity_channel_salt = Param(
            self.channel_set,
            initialize={
                # Nernst-Hartley binary diffusivities of NaCl, HCl, NaOH
                "salt": 2 * 1.33e-9 * 2.03e-9 / (1.33e-9 + 2.03e-9),
                "acid": 2 * 9.31e-9 * 2.03e-9 / (9.31e-9 + 2.03e-9),
                "base": 2 * 1.33e-9 * 5.27e-9 / (1.33e-9 + 5.27e-9),
            },
            mutable=True,
            units=pyunits.m**2 / pyunits.s,
            doc="Binary electrolyte diffusivity used in the DBL (5.7)",
        )
        self.sherwood_coefficient = Param(
            initialize=0.43, mutable=True, units=pyunits.dimensionless
        )
        self.sherwood_re_exponent = Param(
            initialize=0.5, mutable=True, units=pyunits.dimensionless
        )
        self.sherwood_sc_exponent = Param(
            initialize=1 / 3, mutable=True, units=pyunits.dimensionless
        )
        self.ers_cation_conc = Param(
            initialize=740,
            mutable=True,
            units=pyunits.mol / pyunits.m**3,
            doc="Na+ concentration of the ERS, for the end-CEM resistance",
        )

        # ---------------- membrane properties (Table 1) ----------------
        self.membrane_thickness = Var(
            self.membrane_set,
            initialize={"AEM": 4.5e-4, "CEM": 4.4e-4, "AEL": 3e-4, "CEL": 3e-4},
            bounds=(1e-7, 1e-2),
            units=pyunits.m,
            doc="Membrane or BPM-layer thickness",
        )
        self.ion_exchange_capacity = Var(
            self.membrane_set,
            initialize={"AEM": 2.5, "CEM": 2.6, "AEL": 2.37, "CEL": 2.2},
            bounds=(1e-3, 10),
            units=pyunits.mol / pyunits.kg,
            doc="IEC per dry mass",
        )
        self.water_content = Var(
            self.membrane_set,
            initialize={"AEM": 0.34, "CEM": 0.26, "AEL": 0.39, "CEL": 0.44},
            bounds=(1e-3, 0.99),
            units=pyunits.dimensionless,
            doc="Water mass fraction of the wet membrane w_c",
        )
        self.relative_permittivity = Var(
            self.membrane_set,
            # 60 for all membranes (Fan et al. 2022 fit 51-74). With fluxes on
            # the swollen-membrane basis no value reproduces the manufacturer
            # resistances (lugo_bmed_updated.md Section 3.11). Used only with
            # membrane_diffusivity_model='lugo'.
            initialize=60,
            bounds=(1, 100),
            units=pyunits.dimensionless,
            doc="Membrane relative permittivity eps_r (D1)",
        )
        self.polymer_density = Var(
            self.membrane_set,
            initialize=1200,
            bounds=(100, 5000),
            units=pyunits.kg / pyunits.m**3,
            doc="Dry polymer density rho_p (D11)",
        )

        # ---------------- operation and calibration ----------------
        self.current_density = Var(
            time,
            initialize=600,
            bounds=(0, 1e4),
            units=pyunits.A / pyunits.m**2,
            doc="Current density i (uniform along x, D15)",
        )
        self.manning_parameter = Var(
            self.membrane_set,
            initialize=2.0,
            bounds=(1, 10),
            units=pyunits.dimensionless,
            # Kitto & Kamcev (2022) Section 2.2.1: xi ~ 2 as a first
            # approximation for commercial IEMs when b is unknown.
            doc="Manning linear charge density parameter xi = lambda_B / b",
        )
        self.manning_parameter.fix()
        self.condensed_mobility_factor = Var(
            self.membrane_set,
            # Fitted to the manufacturer resistances in 0.1 N NaCl (Lugo et
            # al. 2025 Table 1: AEM 5.1, CEM 7.5, BPM 3.2 ohm cm2 per layer
            # membrane) with this model's equations, fluxes on the
            # swollen-membrane basis (lugo_bmed_updated.md Section 3.11).
            # Kamcev et al. (2018) Table 2: 0.38 (AR103), 0.68 (CR61).
            initialize={"AEM": 0.23, "CEM": 0.24, "AEL": 0.40, "CEL": 0.40},
            bounds=(0, 3),
            units=pyunits.dimensionless,
            doc="alpha of Kamcev et al. (2018) Eq 15, D_cond = alpha D^s / 3 "
            "(membrane_diffusivity_model='kamcev')",
        )
        self.condensed_mobility_factor.fix()
        self.h_leakage_factor = Var(
            initialize=1,
            bounds=(0, 1e3),
            units=pyunits.dimensionless,
            doc="xi_H+: multiplier on D_H+ in the AEM (L-cal, D2)",
        )
        self.thermal_voltage = Var(
            # 0: Lugo's additive 0.3 V has no counterpart once the voltage is
            # split as measured (stack between the end CEMs + electrodes);
            # set 0.3 to compare with Lugo
            initialize=0,
            units=pyunits.V,
            doc="V_t of Lugo Eq 11 (D10)",
        )
        self.electrode_voltage = Var(
            # 6.2 V: measured V_applied minus the modelled stack and ERS drops
            # (Lugo et al. 2025/2026 bench, constant to 0.1 V over the run);
            # Lugo assumes 4.0 V
            # measured V_applied - V_stack - 2 R_ERS i (Section 3.4, 3.8)
            initialize=6.3,
            units=pyunits.V,
            doc="V_el of Lugo Eq 11",
        )
        self.ers_conductivity = Var(
            initialize=mccleskey_conductivity({"Na_+": 0.74, "SO4_2-": 0.37}, 24.0),
            bounds=(1e-6, 1e3),
            units=pyunits.S / pyunits.m,
            doc="Electrode-rinse solution conductivity",
        )
        self.bpm_na_fraction = Var(
            initialize=0.5,
            bounds=(0, 1),
            units=pyunits.dimensionless,
            doc="Na+ share of BPM salt leakage (used if bpm_salt_split=fixed)",
        )
        self.ers_spacer_thickness = Var(
            initialize=2 * 7.6e-4,
            bounds=(1e-6, 1e-1),
            units=pyunits.m,
            doc="Electrode-rinse channel thickness: two stacked spacers "
            "(Lugo et al. 2025, Section 3.3)",
        )
        self.bpm_transition_thickness = Var(
            # 4.5 nm: fitted to the measured voltage between the end CEMs
            # (Lugo 2026 Fig 3a V_cell); Lugo-replica value 6.7 nm
            initialize=4.5e-9,
            bounds=(0, 1e-6),
            units=pyunits.m,
            doc="Total thickness 2*l of the BPM transition layer; calibrated "
            "to Lugo Fig 3b (R_BPM = 1.35e-3 ohm m2 at 15 min). Strathmann et "
            "al. (1997) estimate 2.7 nm",
        )
        for v in (
            self.cell_length,
            self.cell_width,
            self.num_triplets,
            self.spacer_thickness,
            self.spacer_porosity,
            self.shadow_factor,
            self.hydraulic_diameter,
            self.membrane_thickness,
            self.ion_exchange_capacity,
            self.water_content,
            self.relative_permittivity,
            self.polymer_density,
            self.current_density,
            self.h_leakage_factor,
            self.thermal_voltage,
            self.electrode_voltage,
            self.ers_conductivity,
            self.bpm_na_fraction,
            self.ers_spacer_thickness,
            self.bpm_transition_thickness,
        ):
            v.fix()

        self.membrane_area = Expression(
            expr=self.cell_length * self.cell_width,
            doc="Effective area of one membrane A_eff = L*b",
        )

        # ---------------- membrane structure (5.11, L1-L2) ----------------
        @self.Expression(self.membrane_set, doc="Water volume fraction theta_w")
        def water_volume_fraction(b, m):
            vw = b.water_content[m] / b.dens_water
            vp = (1 - b.water_content[m]) / b.polymer_density[m]
            return vw / (vw + vp)

        @self.Expression(
            self.membrane_set, doc="Fixed charge per sorbed-water volume X_cc"
        )
        def fixed_charge(b, m):
            return pyunits.convert(
                b.ion_exchange_capacity[m]
                * (1 - b.water_content[m])
                / b.water_content[m]
                * b.dens_water,
                to_units=pyunits.mol / pyunits.m**3,
            )

        def _temperature(t, x):
            return self.salt.properties[t, x].temperature

        has_td = self.config.has_temperature_dependence

        has_kwt = self.config.has_kw_temperature_dependence

        @self.Expression(time, xdom, doc="Water ionization constant K_w(T)")
        def kw(b, t, x):
            if not has_kwt:
                return b.water_ionization_constant
            tk = _temperature(t, x) / pyunits.K
            # Harned & Robinson (1940); 1 M^2 = 1e6 (mol/m3)^2
            return (
                10 ** (6 - (4470.99 / tk - 6.0875 + 0.01706 * tk))
                * pyunits.mol**2
                / pyunits.m**6
            )

        def _eta_water(tc):
            """Water viscosity in mPa s, Laliberte (2009) Eq 6; tc in deg C."""
            return (tc + 246) / ((0.05594 * tc + 5.2842) * tc + 137.37)

        @self.Expression(
            time,
            xdom,
            doc="D(T)/D(T_ref) of solution species (Stokes-Einstein, T_ref = 25 C)",
        )
        def diffusivity_temperature_factor(b, t, x):
            if not has_td:
                return 1
            temp = _temperature(t, x)
            tc = (temp - 273.15 * pyunits.K) / pyunits.K
            return temp / (298.15 * pyunits.K) * _eta_water(25.0) / _eta_water(tc)

        _ers = {"Na_+": 0.74, "SO4_2-": 0.37}  # mol/kg, 0.37 M Na2SO4 (Table 1)

        @self.Expression(
            time,
            xdom,
            doc="kappa_ERS(T)/kappa_ERS(24 C) from McCleskey (2012); "
            "ers_conductivity is the 24 C value",
        )
        def ers_conductivity_temperature_factor(b, t, x):
            if not has_td:
                return 1
            tc = (_temperature(t, x) - 273.15 * pyunits.K) / pyunits.K
            return mccleskey_conductivity(_ers, tc) / mccleskey_conductivity(_ers, 24.0)

        @self.Expression(time, xdom, doc="eta_w(T)/eta_w(T_ref)")
        def viscosity_temperature_factor(b, t, x):
            if not has_td:
                return 1
            tc = (_temperature(t, x) - 273.15 * pyunits.K) / pyunits.K
            return _eta_water(tc) / _eta_water(25.0)

        @self.Expression(
            time, xdom, self.membrane_set, doc="Mackie-Meares obstruction O (P-L2)"
        )
        def obstruction_factor(b, t, x, m):
            e = Constants.elemental_charge
            na = Constants.avogadro_number
            eps0 = Constants.vacuum_electric_permittivity
            kb = Constants.boltzmann_constant
            cfix = b.water_volume_fraction[m] * b.fixed_charge[m]
            return (
                b.obstruction_theta
                * e**4
                * (na * cfix) ** (2 / 3)
                / (
                    16
                    * math.pi**4
                    * (eps0 * b.relative_permittivity[m]) ** 2
                    * (kb * _temperature(t, x)) ** 2
                )
            )

        has_nid = self.config.has_nonideal_donnan
        has_mcd = self.config.membrane_diffusivity_model == "kamcev"
        has_act = self.config.has_activity_potentials
        if has_nid or has_mcd:
            # Solved for ln r: r spans ~1e-15 (pure-water start) to ~0.5
            self.donnan_log_coion_ratio = Var(
                time,
                xdom,
                self.face_set,
                initialize=-3,
                bounds=(-80, 3),
                units=pyunits.dimensionless,
                doc="ln r, r = membrane co-ion concentration / fixed charge X",
            )

            self.donnan_manning_homotopy = Param(
                initialize=1.0,
                mutable=True,
                doc="Continuation parameter: 0 = ideal Donnan, 1 = Donnan-Manning "
                "(used by initialize)",
            )

            @self.Expression(time, xdom, self.face_set, doc="Co-ion ratio r")
            def donnan_coion_ratio(b, t, x, m, ch):
                return exp(b.donnan_log_coion_ratio[t, x, m, ch])

        @self.Expression(
            time,
            xdom,
            self.membrane_set,
            self.ion_set,
            doc="Membrane-phase ion diffusivity D^m (L1, L-cal)",
        )
        def diffusivity_membrane(b, t, x, m, j):
            th = b.water_volume_fraction[m]
            tau = (th / (2 - th)) ** 2
            d_s = b.diffusivity_solution[j] * b.diffusivity_temperature_factor[t, x]
            if has_mcd:
                # Kamcev et al. (2018), with A(1; X/xi) and f_u at the co-ion
                # ratio r (Kamcev's X = 1/r): the mean of the two faces of a
                # monopolar membrane, the channel face of a BPM layer
                xi = b.manning_parameter[m]
                if m in _MONOPOLAR:
                    rbar = 0.5 * (
                        b.donnan_coion_ratio[t, x, m, _ANODE_SIDE[m]]
                        + b.donnan_coion_ratio[t, x, m, _CATHODE_SIDE[m]]
                    )
                else:
                    rbar = b.donnan_coion_ratio[t, x, m, _LAYER_FACE[m]]
                elec = 1 - _manning_A(1 + 2 * xi * rbar) / 3
                if j in _co_ions(m):
                    # Eq 17
                    d = d_s * tau * elec
                else:
                    # Eq 16: uncondensed fraction f_u = (1/xi + r)/(1 + r)
                    # as co-ions; condensed fraction alpha D^s / 3 (Eq 15)
                    f_u = (1 / xi + rbar) / (1 + rbar)
                    d = d_s * (
                        f_u * tau * elec
                        + (1 - f_u) * b.condensed_mobility_factor[m] / 3
                    )
            else:
                d = d_s * tau * exp(-b.obstruction_factor[t, x, m] * b.charge[j] ** 2)
            if m == "AEM" and j == "H_+":
                d = d * b.h_leakage_factor
            return d

        # ---------------- bulk channel quantities ----------------
        def conc(ch, t, x, j):
            return cvs[ch].properties[t, x].conc_mol_phase_comp["Liq", j]

        tiny = 1e-12  # mol/m3, guards ratios of trace concentrations

        @self.Expression(
            time, xdom, self.channel_set, doc="Osmotic pressure (van 't Hoff, D7)"
        )
        def osmotic_pressure(b, t, x, ch):
            return pyunits.convert(
                b.osmotic_coefficient
                * R
                * _temperature(t, x)
                * sum(conc(ch, t, x, j) for j in _IONS),
                to_units=pyunits.Pa,
            )

        @self.Expression(
            time, xdom, self.channel_set, doc="Solution conductivity (McCleskey 2012)"
        )
        def conductivity_solution(b, t, x, ch):
            props = cvs[ch].properties[t, x]
            tc = (props.temperature - 273.15 * pyunits.K) / pyunits.K
            mol = {
                j: props.molality_phase_comp["Liq", j] / (pyunits.mol / pyunits.kg)
                for j in _IONS
            }
            ionic_strength = 0.5 * sum(mol[j] for j in _IONS)
            sq = sqrt(ionic_strength + 1e-20)
            kappa = 0
            for j in _IONS:
                (l2, l1, l0), (a2, a1, a0), bb = MCCLESKEY_COEFFS[j]
                lam0 = l2 * tc**2 + l1 * tc + l0
                aa = a2 * tc**2 + a1 * tc + a0
                kappa += (lam0 - aa * sq / (1 + bb * sq)) * mol[j]
            return 0.1 * kappa * pyunits.S / pyunits.m

        # ---------------- Donnan face concentrations (multi-ion) ----------------
        def counter_ions(m):
            return _ANIONS if m in ("AEM", "AEL") else _CATIONS

        def co_ions(m):
            return _CATIONS if m in ("AEM", "AEL") else _ANIONS

        c_tiny = tiny * pyunits.mol / pyunits.m**3

        def _donnan(t, x, m, ch):
            """Bulk counter-ion and co-ion sums and sqrt(X^2 + 4 C_ct C_co)."""
            cct = sum(conc(ch, t, x, k) for k in counter_ions(m))
            cco = sum(conc(ch, t, x, k) for k in co_ions(m))
            X = self.fixed_charge[m]
            return cct, cco, sqrt(X**2 + 4 * cct * cco)

        if has_nid:
            # A Var + Constraint rather than an Expression: the Pitzer tree
            # is then built once per (t, x, channel) instead of being
            # expanded into every expression that uses gamma.
            self.ln_gamma_solution = Var(
                time,
                xdom,
                self.channel_set,
                self.ion_set,
                initialize=0,
                bounds=(-10, 10),
                units=pyunits.dimensionless,
                doc="ln of the solution single-ion activity coefficient (Pitzer)",
            )
            _pitzer_cache = {}

            def _pitzer(t, x, ch):
                if (t, x, ch) not in _pitzer_cache:
                    props = cvs[ch].properties[t, x]
                    mol = {
                        k: props.molality_phase_comp["Liq", k]
                        / (pyunits.mol / pyunits.kg)
                        for k in _IONS
                    }
                    _pitzer_cache[t, x, ch] = pitzer.ln_gamma(
                        mol, props.temperature / pyunits.K
                    )
                return _pitzer_cache[t, x, ch]

            @self.Constraint(
                time,
                xdom,
                self.channel_set,
                self.ion_set,
                doc="Pitzer single-ion activity coefficients (pitzer.py)",
            )
            def eq_ln_gamma_solution(b, t, x, ch, j):
                return b.ln_gamma_solution[t, x, ch, j] == _pitzer(t, x, ch)[j]

        def _activity_sums(t, x, m, ch):
            act = {
                k: conc(ch, t, x, k) * exp(self.ln_gamma_solution[t, x, ch, k])
                for k in _IONS
            }
            return (
                sum(act[k] for k in counter_ions(m)),
                sum(act[k] for k in co_ions(m)),
            )

        if has_nid:

            @self.Constraint(
                time,
                xdom,
                self.face_set,
                doc="Donnan-Manning equilibrium (Kitto & Kamcev 2022 Eqs 16, "
                "17, 19, 20, 1:1, xi >= 1) in the co-ion ratio r = C_co^m / X: "
                "r (1/xi + r) exp(-1/(1 + 2 xi r)) = a_ct a_co / X^2",
            )
            def eq_donnan_manning(b, t, x, m, ch):
                xi = b.manning_parameter[m]
                lr = b.donnan_log_coion_ratio[t, x, m, ch]
                r = b.donnan_coion_ratio[t, x, m, ch]
                act_ct, act_co = _activity_sums(t, x, m, ch)
                X = b.fixed_charge[m]
                lam = b.donnan_manning_homotopy
                # log form: well scaled for any r. lam = 0 gives the ideal
                # Donnan r (1 + r) = C_ct C_co / X^2 (initialization only).
                return lr + log(1 - lam + lam / xi + r) - lam / (
                    1 + 2 * xi * r
                ) == log(act_ct * act_co / X**2)

        elif has_mcd:

            @self.Constraint(
                time, xdom, self.face_set, doc="Ideal-Donnan co-ion ratio r"
            )
            def eq_donnan_ratio(b, t, x, m, ch):
                cct, cco, root = _donnan(t, x, m, ch)
                # r (1 + r) = C_ct C_co / X^2 in log form
                return b.donnan_log_coion_ratio[t, x, m, ch] + log(
                    1 + b.donnan_coion_ratio[t, x, m, ch]
                ) == log(cct * cco / b.fixed_charge[m] ** 2)

        @self.Expression(
            time,
            xdom,
            self.face_set,
            self.ion_set,
            doc="Membrane-phase concentration at a face (Donnan-Manning or ideal Donnan, 1:1 ions)",
        )
        def conc_membrane(b, t, x, m, ch, j):
            X = b.fixed_charge[m]
            if has_nid:
                # Donnan-Manning: counter-ions X (1 + r), co-ions X r, each
                # split in proportion to its solution activity c_k gamma_k
                act_ct, act_co = _activity_sums(t, x, m, ch)
                r = b.donnan_coion_ratio[t, x, m, ch]
                a_j = conc(ch, t, x, j) * exp(b.ln_gamma_solution[t, x, ch, j])
                if j in counter_ions(m):
                    return X * (1 + r) * a_j / (act_ct + c_tiny)
                return X * r * a_j / (act_co + c_tiny)
            # Counter-ions C_j lambda, co-ions C_j / lambda, with
            # lambda = (X + root) / (2 C_ct) from membrane electroneutrality.
            cct, cco, root = _donnan(t, x, m, ch)
            if j in counter_ions(m):
                return 0.5 * (X + root) * conc(ch, t, x, j) / (cct + c_tiny)
            return 2 * cct / (X + root) * conc(ch, t, x, j) * cco / (cco + c_tiny)

        @self.Expression(
            time,
            xdom,
            self.face_set,
            doc="ln of the counter-ion Donnan partition coefficient C^m/C",
        )
        def donnan_log_partition(b, t, x, m, ch):
            cct, cco, root = _donnan(t, x, m, ch)
            if has_nid:
                # with activity potentials: the counter-ion solution activity
                # a_ct replaces C_ct. The Manning membrane coefficient is left
                # out: for a near-ideally selective membrane its difference
                # between the faces cancels the activity-gradient term of the
                # internal diffusion potential, which the (concentration)
                # Goldman flux does not carry either.
                den = _activity_sums(t, x, m, ch)[0] if has_act else cct
                return log(
                    b.fixed_charge[m] * (1 + b.donnan_coion_ratio[t, x, m, ch])
                    / (den + c_tiny)
                )
            return log((b.fixed_charge[m] + root) / (2 * (cct + c_tiny)))

        @self.Expression(
            time,
            xdom,
            self.face_set,
            self.ion_set,
            doc="Transport number from the concentrations at one face "
            "(BPM limiting current, diagnostics)",
        )
        def trans_num_face(b, t, x, m, ch, j):
            num = {
                k: b.charge[k] ** 2
                * b.diffusivity_membrane[t, x, m, k]
                * b.conc_membrane[t, x, m, ch, k]
                for k in _IONS
            }
            return num[j] / sum(num.values())

        # ---------------- monopolar membrane fluxes (constant field) ----------------
        self.membrane_field = Var(
            time,
            xdom,
            self.monopolar_set,
            initialize=10,
            units=pyunits.dimensionless,
            doc="Internal potential drop psi = F (phi_anode-face - "
            "phi_cathode-face)/(RT) across the membrane phase",
        )

        @self.Expression(
            time,
            xdom,
            self.monopolar_set,
            self.ion_set,
            doc="Ion flux through a monopolar membrane, Nernst-Planck with a "
            "constant internal field (anode->cathode positive)",
        )
        def flux_ion(b, t, x, m, j):
            y = b.charge[j] * b.membrane_field[t, x, m]
            # theta_w converts the sorbed-water concentrations of Donnan to
            # the swollen-membrane basis on which D^m is defined (Kamcev et
            # al. 2018, Results and SI S1)
            return (
                b.water_volume_fraction[m]
                * b.diffusivity_membrane[t, x, m, j]
                / b.membrane_thickness[m]
                * (
                    b.conc_membrane[t, x, m, _ANODE_SIDE[m], j] * _goldman(y)
                    - b.conc_membrane[t, x, m, _CATHODE_SIDE[m], j] * _goldman(-y)
                )
            )

        @self.Constraint(
            time, xdom, self.monopolar_set, doc="Each membrane carries the current"
        )
        def eq_membrane_current(b, t, x, m):
            return (
                pyunits.convert(
                    F * sum(b.charge[j] * b.flux_ion[t, x, m, j] for j in _IONS),
                    to_units=pyunits.A / pyunits.m**2,
                )
                == b.current_density[t]
            )

        @self.Expression(
            time,
            xdom,
            self.monopolar_set,
            doc="Share of the current carried by the counter-ions",
        )
        def counter_ion_current_share(b, t, x, m):
            return pyunits.convert(
                F
                * sum(b.charge[j] * b.flux_ion[t, x, m, j] for j in counter_ions(m))
                / b.current_density[t],
                to_units=pyunits.dimensionless,
            )

        @self.Expression(
            time, xdom, self.membrane_set, doc="Osmotic permeability L_pm (L6)"
        )
        def osmotic_permeability(b, t, x, m):
            th = b.water_volume_fraction[m]
            return (
                0.2
                * th
                * b.diffusivity_water
                * b.diffusivity_temperature_factor[t, x]
                / ((1 - th) * b.membrane_thickness[m])
                * b.mw_water
                / (b.dens_water * R * _temperature(t, x))
            )

        def lp(t, x, m):
            return self.osmotic_permeability[t, x, m]

        @self.Expression(
            time,
            xdom,
            self.monopolar_set,
            doc="Water flux through a monopolar membrane: electro-osmosis + "
            "osmosis, anode->cathode positive",
        )
        def flux_water(b, t, x, m):
            an, ca = _ANODE_SIDE[m], _CATHODE_SIDE[m]
            eosm = sum(b.hydration_number[j] * b.flux_ion[t, x, m, j] for j in _IONS)
            osm = (
                b.dens_water
                / b.mw_water
                * lp(t, x, m)
                * (b.osmotic_pressure[t, x, ca] - b.osmotic_pressure[t, x, an])
            )
            return eosm + osm

        # ---------------- BPM (5.4, D8) ----------------
        @self.Expression(
            time, xdom, self.bpm_layer_set, doc="Limiting current of a BPM layer (S-ilim)"
        )
        def bpm_layer_limiting_current(b, t, x, lay):
            ch = _LAYER_FACE[lay]
            dna = b.diffusivity_membrane[t, x, lay, "Na_+"]
            dcl = b.diffusivity_membrane[t, x, lay, "Cl_-"]
            dsalt = 2 * dna * dcl / (dna + dcl)
            cco = sum(b.conc_membrane[t, x, lay, ch, k] for k in co_ions(lay))
            tstar = sum(b.trans_num_face[t, x, lay, ch, k] for k in counter_ions(lay))
            return (
                2
                * F
                * dsalt
                * b.water_volume_fraction[lay]
                * cco
                / (b.membrane_thickness[lay] * smooth_max(2 * tstar - 1, 1e-3, 1e-5))
            )

        @self.Expression(time, xdom, doc="BPM limiting current")
        def bpm_limiting_current(b, t, x):
            return smooth_min(
                b.bpm_layer_limiting_current[t, x, "AEL"],
                b.bpm_layer_limiting_current[t, x, "CEL"],
                1e-3 * pyunits.A / pyunits.m**2,
            )

        has_leak = self.config.has_bpm_salt_leakage

        @self.Expression(time, xdom, doc="Share of BPM current carried by salt ions")
        def bpm_salt_trans_num(b, t, x):
            if not has_leak:
                return 0
            return smooth_min(
                1,
                b.bpm_limiting_current[t, x]
                / (b.current_density[t] + 1e-8 * pyunits.A / pyunits.m**2),
                1e-5,
            )

        @self.Expression(time, xdom, doc="Na+ share of the BPM salt current")
        def bpm_na_share(b, t, x):
            if self.config.bpm_salt_split == BPMSaltSplit.fixed:
                return b.bpm_na_fraction
            wna = (
                b.water_volume_fraction["AEL"]
                * b.diffusivity_membrane[t, x, "AEL", "Na_+"]
                * b.conc_membrane[t, x, "AEL", "base", "Na_+"]
            )
            wcl = (
                b.water_volume_fraction["CEL"]
                * b.diffusivity_membrane[t, x, "CEL", "Cl_-"]
                * b.conc_membrane[t, x, "CEL", "acid", "Cl_-"]
            )
            eps = 1e-30 * pyunits.m**2 / pyunits.s * pyunits.mol / pyunits.m**3
            return (wna + 0.5 * eps) / (wna + wcl + eps)

        @self.Expression(
            time,
            xdom,
            self.ion_set,
            doc="Salt-ion flux across the BPM from base to acid (anode->cathode "
            "positive)",
        )
        def flux_bpm(b, t, x, j):
            ts = b.bpm_salt_trans_num[t, x]
            i_f = b.current_density[t] / F
            na = b.bpm_na_share[t, x]
            if j == "Na_+":
                return na * ts * i_f
            if j == "Cl_-":
                return -(1 - na) * ts * i_f
            return 0 * pyunits.mol / pyunits.m**2 / pyunits.s

        @self.Expression(time, xdom, doc="Water-splitting rate in the BPM")
        def bpm_water_splitting(b, t, x):
            return (1 - b.bpm_salt_trans_num[t, x]) * b.current_density[t] / F

        @self.Expression(
            time,
            xdom,
            doc="Water flux across the BPM from base to acid (electro-osmosis "
            "of leaked salt + osmosis)",
        )
        def flux_water_bpm(b, t, x):
            lp_bpm = 1 / (1 / lp(t, x, "AEL") + 1 / lp(t, x, "CEL"))
            eosm = sum(b.hydration_number[j] * b.flux_bpm[t, x, j] for j in _IONS)
            osm = (
                b.dens_water
                / b.mw_water
                * lp_bpm
                * (b.osmotic_pressure[t, x, "acid"] - b.osmotic_pressure[t, x, "base"])
            )
            return eosm + osm

        # ---------------- net fluxes into each channel (Section 6) ----------------
        @self.Expression(
            time,
            xdom,
            self.channel_set,
            self.ion_set,
            doc="Net ion flux into a channel per membrane area",
        )
        def flux_into_channel(b, t, x, ch, j):
            if ch == "salt":
                return b.flux_ion[t, x, "AEM", j] - b.flux_ion[t, x, "CEM", j]
            if ch == "base":
                f = b.flux_ion[t, x, "CEM", j] - b.flux_bpm[t, x, j]
                if j == "OH_-":
                    f = f + b.bpm_water_splitting[t, x]
                return f
            f = b.flux_bpm[t, x, j] - b.flux_ion[t, x, "AEM", j]
            if j == "H_+":
                f = f + b.bpm_water_splitting[t, x]
            return f

        @self.Expression(
            time, xdom, self.channel_set, doc="Net water flux into a channel"
        )
        def flux_water_into_channel(b, t, x, ch):
            if ch == "salt":
                return b.flux_water[t, x, "AEM"] - b.flux_water[t, x, "CEM"]
            if ch == "base":
                return (
                    b.flux_water[t, x, "CEM"]
                    - b.flux_water_bpm[t, x]
                    - 0.5 * b.bpm_water_splitting[t, x]
                )
            return (
                b.flux_water_bpm[t, x]
                - b.flux_water[t, x, "AEM"]
                - 0.5 * b.bpm_water_splitting[t, x]
            )

        # ---------------- recombination (D12) ----------------
        self.recombination_extent = Var(
            time,
            xdom,
            self.channel_set,
            initialize=0,
            units=pyunits.mol / pyunits.s / pyunits.m,
            doc="H+ + OH- -> H2O extent per m of flow path (all triplets)",
        )
        for t in time:
            for ch in _CHANNELS:
                self.recombination_extent[t, self._x_first, ch].fix(0)
                if not self.config.has_recombination:
                    for x in xdom:
                        self.recombination_extent[t, x, ch].fix(0)

        if self.config.has_recombination:

            @self.Constraint(
                time,
                xdom,
                self.channel_set,
                doc="Water equilibrium C_H*C_OH = K_w in a well-conditioned form",
            )
            def eq_recombination(b, t, x, ch):
                if x == b._x_first:
                    return Constraint.Skip
                c0 = pyunits.mol / pyunits.m**3
                ch_ = conc(ch, t, x, "H_+") / c0
                coh = conc(ch, t, x, "OH_-") / c0
                return ch_ + coh == sqrt(
                    (ch_ - coh) ** 2 + 4 * b.kw[t, x] / c0**2
                )

        # ---------------- mass transfer into the control volumes ----------------
        nu = {"Na_+": 0, "Cl_-": 0, "H_+": -1, "OH_-": -1, "H2O": 1}

        def _mt_rule(ch):
            def rule(b, t, x, p, j):
                cv = cvs[ch]
                if j == "H2O":
                    flux = b.flux_water_into_channel[t, x, ch]
                else:
                    flux = b.flux_into_channel[t, x, ch, j]
                return cv.mass_transfer_term[t, x, p, j] == (
                    flux * b.cell_width * b.num_triplets
                    + nu[j] * b.recombination_extent[t, x, ch]
                )

            return rule

        for ch in _CHANNELS:
            cv = cvs[ch]
            setattr(
                self,
                f"eq_mass_transfer_{ch}",
                Constraint(
                    time,
                    xdom,
                    pkg.phase_list,
                    pkg.component_list,
                    rule=_mt_rule(ch),
                    doc=f"Membrane fluxes into the {ch} channel",
                ),
            )

        # ---------------- resistances (L9) ----------------
        def _layer_resistance(thickness, k1, k2):
            """Resistance of a layer with conductivity linear from k1 to k2."""
            return thickness * sum(
                w / (k1 + (k2 - k1) * y) for y, w in zip(_GL_NODES, _GL_WEIGHTS)
            )

        @self.Expression(
            time, xdom, self.face_set, doc="Membrane conductivity at a face (L5)"
        )
        def conductivity_membrane_face(b, t, x, m, ch):
            return pyunits.convert(
                F**2
                / (R * _temperature(t, x))
                * b.water_volume_fraction[m]
                * sum(
                    b.charge[j] ** 2
                    * b.diffusivity_membrane[t, x, m, j]
                    * b.conc_membrane[t, x, m, ch, j]
                    for j in _IONS
                ),
                to_units=pyunits.S / pyunits.m,
            )

        @self.Expression(
            time,
            xdom,
            self.monopolar_set,
            doc="Effective areal resistance of a monopolar membrane, "
            "(RT/F) psi / i (internal drop incl. the diffusion potential)",
        )
        def resistance_membrane(b, t, x, m):
            return pyunits.convert(
                R * _temperature(t, x) / F * b.membrane_field[t, x, m]
                / b.current_density[t],
                to_units=pyunits.ohm * pyunits.m**2,
            )

        has_tr = self.config.has_bpm_transition_resistance
        _C0 = pyunits.mol / pyunits.m**3  # keeps sqrt() dimensionless
        # Strathmann et al. (1997) Eqs 1-5: the transition region holds only
        # water-ionization H+ and OH- (C = sqrt(K_w) each), so
        # R_tr = 2l / kappa_tr, kappa_tr = F^2/(RT) (D_H + D_OH) sqrt(K_w).
        # Written here inside the RT/F^2 bracket of Eq 28 as 2l/(D sqrt(K_w)).
        def transition(t, x):
            if not has_tr:
                return 0 * pyunits.m**2 * pyunits.s / pyunits.mol
            return self.bpm_transition_thickness / (
                (self.diffusivity_solution["H_+"] + self.diffusivity_solution["OH_-"])
                * sqrt(self.kw[t, x] / _C0**2)
                * _C0
            )

        @self.Expression(
            time, xdom, doc="BPM areal resistance (Ledingham 2024 Eq 28 + transition)"
        )
        def resistance_bpm(b, t, x):
            return pyunits.convert(
                R
                * _temperature(t, x)
                / F**2
                * (
                    b.membrane_thickness["AEL"]
                    / (
                        b.water_volume_fraction["AEL"]
                        * b.diffusivity_membrane[t, x, "AEL", "OH_-"]
                        * b.fixed_charge["AEL"]
                    )
                    + b.membrane_thickness["CEL"]
                    / (
                        b.water_volume_fraction["CEL"]
                        * b.diffusivity_membrane[t, x, "CEL", "H_+"]
                        * b.fixed_charge["CEL"]
                    )
                    + transition(t, x) / b.diffusivity_temperature_factor[t, x]
                ),
                to_units=pyunits.ohm * pyunits.m**2,
            )

        @self.Expression(
            time, xdom, self.channel_set, doc="Channel solution areal resistance"
        )
        def resistance_solution(b, t, x, ch):
            return pyunits.convert(
                b.shadow_factor * b.spacer_thickness / b.conductivity_solution[t, x, ch],
                to_units=pyunits.ohm * pyunits.m**2,
            )

        @self.Expression(time, xdom, doc="Resistance of one end CEM facing the ERS")
        def resistance_cem_ers(b, t, x):
            X = b.fixed_charge["CEM"]
            cct = 0.5 * X * (1 + sqrt(1 + 4 * (b.ers_cation_conc / X) ** 2))
            kappa = (
                F**2
                / (R * _temperature(t, x))
                * b.water_volume_fraction["CEM"]
                * b.diffusivity_membrane[t, x, "CEM", "Na_+"]
                * cct
            )
            return pyunits.convert(
                b.membrane_thickness["CEM"] / kappa,
                to_units=pyunits.ohm * pyunits.m**2,
            )

        # Diffusion boundary layers (5.7, D18)
        @self.Expression(time, xdom, self.channel_set, doc="Channel velocity")
        def velocity(b, t, x, ch):
            return cvs[ch].properties[t, x].flow_vol_phase["Liq"] / (
                b.num_triplets * b.cell_width * b.spacer_thickness * b.spacer_porosity
            )

        @self.Expression(time, xdom, self.channel_set, doc="Sherwood number")
        def sherwood(b, t, x, ch):
            nu = b.kinematic_viscosity * b.viscosity_temperature_factor[t, x]
            re = b.velocity[t, x, ch] * b.hydraulic_diameter / nu
            sc = nu / (
                b.diffusivity_channel_salt[ch] * b.diffusivity_temperature_factor[t, x]
            )
            return (
                b.sherwood_coefficient
                * re**b.sherwood_re_exponent
                * sc**b.sherwood_sc_exponent
            )

        @self.Expression(time, xdom, self.channel_set, doc="DBL thickness d_h/Sh")
        def dbl_thickness(b, t, x, ch):
            return b.hydraulic_diameter / b.sherwood[t, x, ch]

        @self.Expression(
            time,
            xdom,
            self.face_set,
            doc="Surface/bulk ratio of counter-ion concentration at a face",
        )
        def dbl_conc_ratio(b, t, x, m, ch):
            ct = counter_ions(m)
            cb = sum(conc(ch, t, x, k) for k in ct)
            dsol = {k: b.diffusivity_solution[k] * conc(ch, t, x, k) for k in _IONS}
            t_sol = sum(dsol[k] for k in ct) / sum(dsol.values())
            if m in _MONOPOLAR:
                t_mem = b.counter_ion_current_share[t, x, m]
            else:
                t_mem = 1
            km = (
                b.diffusivity_channel_salt[ch]
                * b.diffusivity_temperature_factor[t, x]
                / b.dbl_thickness[t, x, ch]
            )
            dc = (t_mem - t_sol) * b.current_density[t] / (F * km)
            if (m, ch) in _DEPLETING_FACES:
                return smooth_max(1 - dc / cb, 1e-2, 1e-4)
            return 1 + dc / (cb + tiny * pyunits.mol / pyunits.m**3)

        @self.Expression(time, xdom, self.face_set, doc="DBL areal resistance")
        def resistance_dbl(b, t, x, m, ch):
            if not self.config.has_diffusion_boundary_layer:
                return 0 * pyunits.ohm * pyunits.m**2
            k_b = b.conductivity_solution[t, x, ch]
            return pyunits.convert(
                _layer_resistance(
                    b.dbl_thickness[t, x, ch], k_b, k_b * b.dbl_conc_ratio[t, x, m, ch]
                ),
                to_units=pyunits.ohm * pyunits.m**2,
            )

        @self.Expression(
            time,
            xdom,
            doc="Ohmic areal resistance of one triplet outside the IEMs (the "
            "IEM voltages come from their fluxes, voltage_iem_internal)",
        )
        def resistance_triplet(b, t, x):
            return (
                b.resistance_bpm[t, x]
                + sum(b.resistance_solution[t, x, ch] for ch in _CHANNELS)
                + sum(b.resistance_dbl[t, x, m, ch] for (m, ch) in _FACES)
            )

        @self.Expression(time, xdom, doc="Areal resistance of one electrode-rinse channel")
        def resistance_ers(b, t, x):
            return pyunits.convert(
                b.shadow_factor
                * b.ers_spacer_thickness
                / (b.ers_conductivity * b.ers_conductivity_temperature_factor[t, x]),
                to_units=pyunits.ohm * pyunits.m**2,
            )

        @self.Expression(time, xdom, doc="Stack ohmic areal resistance outside the IEMs (L9 without R_AEM, R_CEM)")
        def resistance_cell(b, t, x):
            return b.num_triplets * b.resistance_triplet[t, x] + 2 * (
                b.resistance_cem_ers[t, x] + b.resistance_ers[t, x]
            )

        # ---------------- potentials (L10-L11) ----------------
        def _rt_f(t, x):
            return pyunits.convert(R * _temperature(t, x) / F, to_units=pyunits.V)

        @self.Expression(
            time,
            xdom,
            self.monopolar_set,
            doc="Sum of the two Donnan potentials of a monopolar membrane, "
            "anode bulk to cathode bulk",
        )
        def potential_donnan(b, t, x, m):
            # ln of the cation partition coefficient: +ln(lambda_ct) for the
            # CEM, -ln(lambda_ct) for the AEM
            sgn = 1 if m == "CEM" else -1
            return (
                sgn
                * _rt_f(t, x)
                * (
                    b.donnan_log_partition[t, x, m, _ANODE_SIDE[m]]
                    - b.donnan_log_partition[t, x, m, _CATHODE_SIDE[m]]
                )
            )

        @self.Expression(
            time, xdom, self.monopolar_set, doc="Internal voltage drop (RT/F) psi"
        )
        def voltage_iem_internal(b, t, x, m):
            return _rt_f(t, x) * b.membrane_field[t, x, m]

        @self.Expression(time, xdom, doc="BPM potential from the pH difference")
        def potential_bpm(b, t, x):
            prod = conc("acid", t, x, "H_+") * conc("base", t, x, "OH_-")
            if has_act:
                prod = prod * exp(
                    b.ln_gamma_solution[t, x, "acid", "H_+"]
                    + b.ln_gamma_solution[t, x, "base", "OH_-"]
                )
            return _rt_f(t, x) * log(
                (prod + 1e-30 * pyunits.mol**2 / pyunits.m**6) / b.kw[t, x]
            )

        @self.Expression(
            time,
            xdom,
            doc="Local membrane voltage: Donnan potentials of the IEMs + BPM "
            "potential (Lugo's V_m, L10)",
        )
        def voltage_membrane_x(b, t, x):
            return b.num_triplets * (
                sum(b.potential_donnan[t, x, m] for m in _MONOPOLAR)
                + b.potential_bpm[t, x]
            )

        @self.Expression(
            time,
            xdom,
            doc="Local V_cell: ohmic drop outside the IEMs + IEM internal "
            "drops + V_t (Lugo's R_cell i + V_t)",
        )
        def voltage_cell_x(b, t, x):
            return (
                pyunits.convert(
                    b.resistance_cell[t, x] * b.current_density[t], to_units=pyunits.V
                )
                + b.num_triplets
                * sum(b.voltage_iem_internal[t, x, m] for m in _MONOPOLAR)
                + b.thermal_voltage
            )

        @self.Expression(time, xdom, doc="Local applied voltage (L11)")
        def voltage_applied_x(b, t, x):
            return (
                b.voltage_cell_x[t, x]
                + b.voltage_membrane_x[t, x]
                + b.electrode_voltage
            )

        @self.Expression(
            time,
            xdom,
            doc="Local voltage across the triplets and both end CEMs, ohmic "
            "drops and membrane potentials: what the wires between the ERS "
            "spacers and the end CEMs measure (Lugo et al. 2025, Section 3.3)",
        )
        def voltage_stack_x(b, t, x):
            return (
                b.voltage_cell_x[t, x]
                - b.thermal_voltage
                - 2
                * pyunits.convert(
                    b.resistance_ers[t, x] * b.current_density[t], to_units=pyunits.V
                )
                + b.voltage_membrane_x[t, x]
            )

        self._trap_w = _trapezoid_weights(list(xdom))

        def _avg(expr_comp, *idx):
            return lambda b, t: sum(
                w * expr_comp[(t, x) + idx] for x, w in b._trap_w.items()
            )

        # Constant-current mode: nothing depends on the voltage, so it is an
        # Expression. (As a Var with an equality constraint it cannot be
        # converged at t = 0 of the batch, where V ~ 1e5 V.)
        self.voltage_applied = Expression(
            time,
            rule=_avg(self.voltage_applied_x),
            doc="Stack applied voltage (length average of L11)",
        )
        self.voltage_cell = Expression(time, rule=_avg(self.voltage_cell_x))
        self.voltage_stack = Expression(time, rule=_avg(self.voltage_stack_x))
        self.voltage_membrane = Expression(time, rule=_avg(self.voltage_membrane_x))
        self.resistance_cell_avg = Expression(time, rule=_avg(self.resistance_cell))
        self.resistance_membrane_avg = Expression(
            time,
            self.monopolar_set,
            rule=lambda b, t, m: sum(
                w * b.resistance_membrane[t, x, m] for x, w in b._trap_w.items()
            ),
        )
        self.resistance_bpm_avg = Expression(time, rule=_avg(self.resistance_bpm))
        self.resistance_cem_ers_avg = Expression(
            time, rule=_avg(self.resistance_cem_ers)
        )
        self.resistance_solution_avg = Expression(
            time,
            self.channel_set,
            rule=lambda b, t, ch: sum(
                w * b.resistance_solution[t, x, ch] for x, w in b._trap_w.items()
            ),
        )
        self.resistance_dbl_avg = Expression(
            time,
            self.face_set,
            rule=lambda b, t, m, ch: sum(
                w * b.resistance_dbl[t, x, m, ch] for x, w in b._trap_w.items()
            ),
        )

        # ---------------- performance ----------------
        @self.Expression(time, doc="Stack current")
        def current(b, t):
            return b.current_density[t] * b.membrane_area

        @self.Expression(time, doc="Electrical power")
        def power(b, t):
            return pyunits.convert(
                b.voltage_applied[t] * b.current[t], to_units=pyunits.W
            )

        def _ce(ch, j):
            def rule(b, t):
                cv = cvs[ch]
                x0, x1 = xdom.first(), xdom.last()
                dn = (
                    cv.properties[t, x1].flow_mol_phase_comp["Liq", j]
                    - cv.properties[t, x0].flow_mol_phase_comp["Liq", j]
                )
                return F * dn / (b.num_triplets * b.current[t])

            return rule

        self.current_efficiency_acid = Expression(
            time, rule=_ce("acid", "H_+"), doc="H+ current efficiency (continuous L12)"
        )
        self.current_efficiency_base = Expression(
            time, rule=_ce("base", "OH_-"), doc="OH- current efficiency (continuous L12)"
        )

        # ---------------- charge diagnostics (Section 11) ----------------
        @self.Expression(
            time,
            xdom,
            self.channel_set,
            doc="Net current density of ions entering a channel, F*sum(z*flux); "
            "zero for an electroneutral formulation",
        )
        def charge_flux_into_channel(b, t, x, ch):
            return pyunits.convert(
                F * sum(b.charge[j] * b.flux_into_channel[t, x, ch, j] for j in _IONS),
                to_units=pyunits.A / pyunits.m**2,
            )

        @self.Expression(
            time,
            xdom,
            self.channel_set,
            doc="Net charge concentration sum(z*C) of the channel solution",
        )
        def charge_concentration(b, t, x, ch):
            return sum(b.charge[j] * conc(ch, t, x, j) for j in _IONS)

    # ------------------------------------------------------------------
    def calculate_scaling_factors(self):
        super().calculate_scaling_factors()
        for v in (self.cell_length, self.cell_width):
            iscale.set_scaling_factor(v, 1 / max(value(v), 1e-6), overwrite=False)
        iscale.set_scaling_factor(self.current_density, 1e-2, overwrite=False)

        for ch in _CHANNELS:
            cv = getattr(self, ch)
            eq = getattr(self, f"eq_mass_transfer_{ch}")
            for (t, x, p, j), c in eq.items():
                sf = iscale.get_scaling_factor(
                    cv.properties[t, x].flow_mol_phase_comp[p, j], default=1
                )
                # flow per unit length ~ flow / L
                sf = sf * value(self.cell_length)
                iscale.set_scaling_factor(
                    cv.mass_transfer_term[t, x, p, j], sf, overwrite=False
                )
                iscale.constraint_scaling_transform(c, sf, overwrite=False)
            for t in self.flowsheet().time:
                for x in cv.length_domain:
                    sf = max(
                        iscale.get_scaling_factor(
                            cv.properties[t, x].flow_mol_phase_comp["Liq", j],
                            default=1,
                        )
                        for j in ("H_+", "OH_-")
                    )
                    iscale.set_scaling_factor(
                        self.recombination_extent[t, x, ch],
                        sf * value(self.cell_length),
                        overwrite=False,
                    )
        if self.config.has_recombination:
            for c in self.eq_recombination.values():
                iscale.constraint_scaling_transform(c, 1, overwrite=False)
        for v in self.membrane_field.values():
            iscale.set_scaling_factor(v, 0.1, overwrite=False)
        sf_i = 1 / max(value(self.current_density[self.flowsheet().time.first()]), 1)
        for c in self.eq_membrane_current.values():
            iscale.constraint_scaling_transform(c, sf_i, overwrite=False)

    # ------------------------------------------------------------------
    def initialize_build(
        self,
        state_args=None,
        outlvl=idaeslog.NOTSET,
        solver=None,
        optarg=None,
    ):
        """
        Initialize by copying each channel's inlet state along the flow path,
        initializing the control volumes, then solving the full unit.
        """
        init_log = idaeslog.getInitLogger(self.name, outlvl, tag="unit")
        solve_log = idaeslog.getSolveLogger(self.name, outlvl, tag="unit")
        opt = get_solver(solver, optarg)

        flags = {}
        for ch in _CHANNELS:
            cv = getattr(self, ch)
            x0 = cv.length_domain.first()
            for t in self.flowsheet().time:
                inlet = cv.properties[t, x0]
                for x in cv.length_domain:
                    if x == x0:
                        continue
                    sb = cv.properties[t, x]
                    for idx, v in sb.flow_mol_phase_comp.items():
                        v.set_value(value(inlet.flow_mol_phase_comp[idx]))
                    sb.temperature.set_value(value(inlet.temperature))
                    sb.pressure.set_value(value(inlet.pressure))
            flags[ch] = cv.initialize(
                outlvl=outlvl, optarg=optarg, solver=solver, hold_state=True
            )
        init_log.info_high("Control volumes initialized")

        # Non-ideal Donnan: homotopy in the solution activity coefficients.
        # The first solves use ideal solution activities (ln gamma fixed at 0);
        # the Pitzer coefficients are switched on afterwards.
        nid = self.config.has_nonideal_donnan
        if nid:
            self.eq_ln_gamma_solution.deactivate()
            self.ln_gamma_solution.fix(0)
            self.donnan_manning_homotopy.set_value(0)

        # Donnan co-ion ratios: solve the scalar face equilibria directly
        if hasattr(self, "donnan_log_coion_ratio"):
            nid = self.config.has_nonideal_donnan
            for (t, x, m, ch), v in self.donnan_log_coion_ratio.items():
                X = value(self.fixed_charge[m])
                ions = [j for j in _IONS]
                cc = {j: value(getattr(self, ch).properties[t, x]
                               .conc_mol_phase_comp["Liq", j]) for j in ions}
                if nid:
                    g = {j: math.exp(value(self.ln_gamma_solution[t, x, ch, j]))
                         for j in ions}
                else:
                    g = {j: 1.0 for j in ions}
                cations = sum(cc[j] * g[j] for j in _CATIONS)
                anions = sum(cc[j] * g[j] for j in _ANIONS)
                rhs = cations * anions / X**2
                # ideal Donnan r (1 + r) = rhs (the Donnan-Manning form is
                # reached by continuation below)
                v.set_value(math.log(max(2 * rhs / (1 + math.sqrt(1 + 4 * rhs)), 1e-35)))

        # Internal field from the ohmic estimate psi = i l F / (RT kappa_mean)
        F = value(Constants.faraday_constant)
        R = value(Constants.gas_constant)
        for (t, x, m), v in self.membrane_field.items():
            k1 = value(self.conductivity_membrane_face[t, x, m, _ANODE_SIDE[m]])
            k2 = value(self.conductivity_membrane_face[t, x, m, _CATHODE_SIDE[m]])
            temp = value(self.salt.properties[t, x].temperature)
            v.set_value(
                value(self.current_density[t]) * value(self.membrane_thickness[m])
                * F / (R * temp * 0.5 * (k1 + k2))
            )

        for t in self.flowsheet().time:
            for ch in _CHANNELS:
                for x in self.salt.length_domain:
                    if not self.recombination_extent[t, x, ch].fixed:
                        self.recombination_extent[t, x, ch].set_value(0)

        # Stage 1: solve without recombination (extents fixed at 0); stage 2:
        # release the extents and add the equilibrium constraints.
        if self.config.has_recombination:
            self.eq_recombination.deactivate()
            free = [
                v for k, v in self.recombination_extent.items()
                if k[1] != self._x_first
            ]
            for v in free:
                v.fix(0)
            with idaeslog.solver_log(solve_log, idaeslog.DEBUG) as slc:
                res = opt.solve(self, tee=slc.tee)
            init_log.info_high(
                f"Stage 1 (no recombination): {idaeslog.condition(res)}"
            )
            self.eq_recombination.activate()
            for v in free:
                v.unfix()

        with idaeslog.solver_log(solve_log, idaeslog.DEBUG) as slc:
            res = opt.solve(self, tee=slc.tee)
        init_log.info_high(f"Unit solve: {idaeslog.condition(res)}")
        if nid:
            res = self._nonideal_donnan_continuation(opt, solve_log, init_log)

        for ch in _CHANNELS:
            getattr(self, ch).release_state(flags[ch], outlvl)

        if not check_optimal_termination(res):
            raise InitializationError(
                f"{self.name} failed to initialize: {res.solver.termination_condition}"
            )
        init_log.info(f"Initialization complete: {idaeslog.condition(res)}")

    def _nonideal_donnan_continuation(self, opt, solve_log, init_log):
        """From the ideal-Donnan solution, step the Donnan-Manning
        continuation parameter to 1 (halving the step after a failed solve),
        then switch on the Pitzer solution activity coefficients."""
        from pyomo.util.calc_var_value import calculate_variable_from_constraint
        from pyomo.environ import Var as _Var

        def attempt():
            saved = [(v, v.value) for v in
                     self.component_data_objects(_Var, descend_into=True)]
            with idaeslog.solver_log(solve_log, idaeslog.DEBUG) as slc:
                res = opt.solve(self, tee=slc.tee, load_solutions=False)
            if check_optimal_termination(res):
                self.solutions.load_from(res)
                return res
            for v, val in saved:
                v.set_value(val, skip_validation=True)
            return None

        lam, step = 0.0, 1.0
        while lam < 1:
            trial = min(1.0, lam + step)
            self.donnan_manning_homotopy.set_value(trial)
            res = attempt()
            if res is None:
                step /= 2
                self.donnan_manning_homotopy.set_value(lam)
                if step < 1 / 64:
                    raise InitializationError(
                        f"{self.name}: Donnan-Manning continuation stalled at "
                        f"lambda = {lam}"
                    )
            else:
                lam = trial
                init_log.info_high(f"Donnan-Manning continuation: lambda = {lam}")
        self.ln_gamma_solution.unfix()
        self.eq_ln_gamma_solution.activate()
        for idx, v in self.ln_gamma_solution.items():
            calculate_variable_from_constraint(v, self.eq_ln_gamma_solution[idx])
        with idaeslog.solver_log(solve_log, idaeslog.DEBUG) as slc:
            res = opt.solve(self, tee=slc.tee)
        init_log.info_high(f"Pitzer activities on: {idaeslog.condition(res)}")
        return res

    # ------------------------------------------------------------------
    def _get_stream_table_contents(self, time_point=0):
        ports = {}
        for ch in _CHANNELS:
            ports[f"{ch} inlet"] = getattr(self, f"inlet_{ch}")
            ports[f"{ch} outlet"] = getattr(self, f"outlet_{ch}")
        return create_stream_table_dataframe(ports, time_point=time_point)

    def _get_performance_contents(self, time_point=0):
        t = time_point
        x1 = self.salt.length_domain.last()
        var_dict = {"Current density": self.current_density[t]}
        expr_dict = {
            "Applied voltage": self.voltage_applied[t],
            "Cell voltage (R_cell*i + V_t)": self.voltage_cell[t],
            "Membrane voltage V_m": self.voltage_membrane[t],
            "Stack areal resistance": self.resistance_cell_avg[t],
            "Power": self.power[t],
            "CE acid (H+)": self.current_efficiency_acid[t],
            "CE base (OH-)": self.current_efficiency_base[t],
            "BPM salt transport number (outlet)": self.bpm_salt_trans_num[t, x1],
        }
        for ch in _CHANNELS:
            expr_dict[f"Charge flux into {ch} (outlet), A/m2"] = (
                self.charge_flux_into_channel[t, x1, ch]
            )
        return {"vars": var_dict, "exprs": expr_dict}
