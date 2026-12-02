#################################################################################
# Bipolar membrane electrodialysis (BMED) stack model after
#
#   A. Lugo et al. (2026), "Techno-economic and process model of bipolar
#   membrane electrodialysis ...", J. Membr. Sci. 742, 125113.
#
# Equation derivation, closures and interpretation decisions (D1-D19) are in
#   unit_models/documentation/lugo_bmed_equations.md
# Equation tags used in the comments below (L1, P-L7, S-ilim, ...) refer to
# that document.
#
# This model follows Lugo's formulation as written, including its known
# charge-balance weaknesses (equations doc, Section 11). Fixes belong in
# lugo_bmed_updated.py.
#################################################################################
"""
Steady-state 1D BMED stack model (Lugo et al. 2026).

Stack layout (one triplet, anode on the left)::

    ... | AEM | salt | CEM | base | BPM [AEL | CEL] | acid | AEM | ...

Three ``ControlVolume1DBlock`` channels (``salt``, ``acid``, ``base``) share one
flow-path length. Each channel's material balance receives the membrane fluxes
through ``mass_transfer_term`` (mol s^-1 per m of flow path):

    mass_transfer_term = (net flux into channel) * cell_width * num_triplets
                         + recombination extent (optional)

The model runs in constant-current mode with a uniform current density along
the flow path (decision D15). The stack voltage is the length average of the
local voltage.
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

__author__ = "brine_valorization"

_log = idaeslog.getLogger(__name__)


class TransportNumberBasis(Enum):
    """Where the membrane transport numbers (L4) are evaluated.

    channel_face
        Each channel uses the transport numbers of its bounding membranes
        evaluated with the Donnan concentrations at the face touching that
        channel ("t of the ion within the IEMs present in the channel of
        focus", Lugo Eq 7). Migration is then not conserved across a
        membrane, but no channel can be drained of an ion it does not
        contain.
    membrane_average
        One transport number per membrane, from the average of its two face
        concentrations (the original proposal for L4). Conserves mass across
        the membrane, but with uncoupled Nernst-Planck fluxes it removes
        co-ions (e.g. Na+ through the AEM) from channels that hold none, so
        it can be infeasible.
    salt_face
        Conservative closure built on the salt-face transport numbers. The
        counter-ion fluxes (Na+, H+ through the CEM; Cl-, OH- through the AEM)
        use their transport numbers at the salt face, on both sides of the
        membrane. The rest of the current, carried by co-ions at the salt
        face, leaves the product channel (acid or base) as that channel's own
        co-ions, split by their face weights z^2 D C. It is scaled by
        C_co/(C_co + ``coion_availability_conc``) so that a nearly ion-free
        product channel is not drained. Every ion flux is single-valued, so
        the migration conserves ions. This is not Lugo's stated closure; it
        tests whether co-ion leakage driven by the concentrated brine is the
        OH-/H+ loss the replica lacks (validation doc).
    """

    channel_face = 0
    membrane_average = 1
    salt_face = 2


class BPMSaltSplit(Enum):
    """How the BPM salt-leakage current splits between Na+ and Cl- (5.4)."""

    selectivity = 0  # Ledingham-style like-charge selectivity, D*C weights
    fixed = 1  # fixed fraction ``bpm_na_fraction``
    # Culcasi et al. (2022) Eqs 6-11 (Lugo ref [22]): in each layer the
    # counter-ion carries (1 - c) and the co-ion c of the salt current, with
    # c = ``bpm_coion_fraction`` (0.01); each channel sees the layer facing it,
    # so the BPM salt fluxes are not conserved (Lugo replica).
    culcasi = 2


class IEMTransportIons(Enum):
    """Ions entering the monopolar-membrane transport numbers (Lugo Eq 4).

    all_ions
        t_j over Na+, Cl-, H+ and OH- (equations doc L4).
    salt_ions
        Lugo: "the transport number for the salt ions (Na+ and Cl-) in IEMs"
        (Section 2.2). t_j is taken over Na+ and Cl- only, so H+ and OH-
        cross the IEMs by diffusion alone ("proton leakage ... occurs due to
        the diffusion of protons", Section 3.1).
    """

    all_ions = 0
    salt_ions = 1


class BPMLimitingCurrent(Enum):
    """Limiting current of the BPM salt leakage.

    strathmann
        Per-layer limiting current from the co-ion uptake of each layer
        (Strathmann et al. 1997, equations doc S-ilim); the smaller layer
        controls.
    bulk_salt
        i_lim = D_NaCl F <C_Na> / (l_BPM / 2) with <C_Na> the mean Na+
        concentration of the acid and base channels and D_NaCl the solution
        diffusivity of NaCl. This is the form of the collaborator review [R]
        (its Eq 24), which Lugo does not print; it is kept as a hypothesis of
        what Lugo's code does, not as a literature closure.
    """

    strathmann = 0
    bulk_salt = 1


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
# Membrane faces: (membrane, channel)
_FACES = (
    ("AEM", "acid"),
    ("AEM", "salt"),
    ("CEM", "salt"),
    ("CEM", "base"),
    ("AEL", "base"),
    ("CEL", "acid"),
)
# Faces at which the counter-ions leave the channel (concentration polarization
# depletes the channel side); all other faces are enriched.
_DEPLETING_FACES = (("AEM", "salt"), ("CEM", "salt"))
# Five-point Gauss-Legendre rule on [0, 1], used for the resistance of a layer
# whose conductivity varies linearly across it (Ledingham 2024 Eq 20-23).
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

# McCleskey et al. (2012) Table 1: lambda0(T), A(T) as (a2, a1, a0) for
# a2*T^2 + a1*T + a0 with T in deg C, and B. Units mS kg cm^-1 mol^-1.
MCCLESKEY_COEFFS = {
    "Na_+": ((0.003763, 0.8770, 26.23), (0.000227, 1.141, 32.07), 1.7),
    "Cl_-": ((0.003817, 1.337, 40.99), (0.00613, 0.9469, 22.01), 1.5),
    "H_+": ((-0.01414, 5.355, 224.2), (-0.00918, 1.842, 39.23), 0.3),
    "OH_-": ((0.003396, 2.925, 121.3), (0.009933, 0.1086, 35.90), 0.01),
    "SO4_2-": ((0.01037, 2.838, 82.37), (0.03324, 5.889, 193.5), 2.6),
}
_MCCLESKEY_CHARGE = {"Na_+": 1, "Cl_-": -1, "H_+": 1, "OH_-": -1, "SO4_2-": -2}


def mccleskey_conductivity(molality, temperature_C):
    """Solution conductivity (S/m) from McCleskey et al. (2012) Eqs 7-9.

    Args:
        molality: dict of ion name -> molality (mol/kg), plain floats
        temperature_C: temperature in deg C
    """
    T = temperature_C
    ionic_strength = 0.5 * sum(
        m * _MCCLESKEY_CHARGE[j] ** 2 for j, m in molality.items()
    )
    sqrt_i = math.sqrt(ionic_strength)
    kappa = 0.0  # mS/cm
    for j, m in molality.items():
        (l2, l1, l0), (a2, a1, a0), b = MCCLESKEY_COEFFS[j]
        lam0 = l2 * T**2 + l1 * T + l0
        a = a2 * T**2 + a1 * T + a0
        kappa += (lam0 - a * sqrt_i / (1 + b * sqrt_i)) * m
    return 0.1 * kappa


def smooth_max(a, b, eps):
    """Smooth max(a, b); eps may carry units (unlike idaes.core.util.math)."""
    return 0.5 * (a + b + eps * sqrt(((a - b) / eps) ** 2 + 1))


def smooth_min(a, b, eps):
    """Smooth min(a, b); eps may carry units."""
    return 0.5 * (a + b - eps * sqrt(((a - b) / eps) ** 2 + 1))


def _trapezoid_weights(points):
    """Weights of the trapezoid rule on sorted points of [0, 1]."""
    pts = sorted(points)
    n = len(pts)
    span = pts[-1] - pts[0]
    w = {}
    for k, x in enumerate(pts):
        left = x - pts[k - 1] if k > 0 else 0.0
        right = pts[k + 1] - x if k < n - 1 else 0.0
        w[x] = 0.5 * (left + right) / span
    return w


@declare_process_block_class("LugoBMED")
class LugoBMEDData(InitializationMixin, UnitModelBlockData):
    """
    1D BMED stack model after Lugo et al. (2026), constant-current operation.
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
        "transport_number_basis",
        ConfigValue(
            default=TransportNumberBasis.channel_face,
            domain=In(TransportNumberBasis),
            description="Where membrane transport numbers are evaluated",
            doc="See TransportNumberBasis.",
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
        "iem_transport_ions",
        ConfigValue(
            default=IEMTransportIons.all_ions,
            domain=In(IEMTransportIons),
            description="Ions in the IEM transport numbers (Lugo Eq 4)",
            doc="See IEMTransportIons.",
        ),
    )
    CONFIG.declare(
        "bpm_limiting_current",
        ConfigValue(
            default=BPMLimitingCurrent.strathmann,
            domain=In(BPMLimitingCurrent),
            description="BPM limiting-current closure",
            doc="See BPMLimitingCurrent.",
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

    # ------------------------------------------------------------------
    def build(self):
        super().build()

        pkg = self.config.property_package
        missing = [j for j in _IONS if j not in pkg.component_list]
        if missing or "H2O" not in pkg.component_list:
            raise ConfigurationError(
                f"LugoBMED needs components H2O, {', '.join(_IONS)} in the "
                f"property package; missing: {missing}"
            )
        extra = [
            j for j in pkg.solute_set if j not in _IONS
        ]
        if extra:
            raise ConfigurationError(
                f"LugoBMED supports only {_IONS}; found extra solutes {extra}"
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
        self.permselectivity = Var(
            self.membrane_set,
            initialize={"AEM": 0.92, "CEM": 0.99, "AEL": 0.92, "CEL": 0.95},
            bounds=(0, 1),
            units=pyunits.dimensionless,
            doc="Permselectivity alpha",
        )
        self.relative_permittivity = Var(
            self.membrane_set,
            # AEM/CEM: 45, tuned to Lugo Fig 3b (R_AEM, R_CEM at 15 min);
            # BPM layers: 60 (Fan et al. 2022 fit 51-74; R_BPM is calibrated
            # through bpm_transition_thickness instead)
            initialize={"AEM": 45, "CEM": 45, "AEL": 60, "CEL": 60},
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
        self.h_leakage_factor = Var(
            initialize=1,
            bounds=(0, 1e3),
            units=pyunits.dimensionless,
            doc="xi_H+: multiplier on D_H+ in the AEM (L-cal, D2)",
        )
        self.thermal_voltage = Var(
            initialize=0.3,
            units=pyunits.V,
            doc="V_t of Lugo Eq 11 (D10)",
        )
        self.electrode_voltage = Var(
            initialize=4.0,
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
        self.bpm_coion_fraction = Var(
            initialize=0.01,
            bounds=(0, 1),
            units=pyunits.dimensionless,
            doc="Co-ion share of a BPM layer's salt current (Culcasi 2022 Eqs 6-7)",
        )
        self.bpm_transition_thickness = Var(
            initialize=6.7e-9,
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
            self.permselectivity,
            self.relative_permittivity,
            self.polymer_density,
            self.current_density,
            self.h_leakage_factor,
            self.thermal_voltage,
            self.electrode_voltage,
            self.ers_conductivity,
            self.bpm_na_fraction,
            self.bpm_coion_fraction,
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

        @self.Expression(
            time,
            xdom,
            self.membrane_set,
            self.ion_set,
            doc="Membrane-phase ion diffusivity D^m (L1, L-cal)",
        )
        def diffusivity_membrane(b, t, x, m, j):
            th = b.water_volume_fraction[m]
            d = (
                b.diffusivity_solution[j]
                * b.diffusivity_temperature_factor[t, x]
                * (th / (2 - th)) ** 2
                * exp(-b.obstruction_factor[t, x, m] * b.charge[j] ** 2)
            )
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

        # ---------------- Donnan face concentrations (L3, D3) ----------------
        def counter_ions(m):
            return _ANIONS if m in ("AEM", "AEL") else _CATIONS

        def co_ions(m):
            return _CATIONS if m in ("AEM", "AEL") else _ANIONS

        @self.Expression(
            time,
            xdom,
            self.face_set,
            self.ion_set,
            doc="Membrane-phase concentration at a face (Donnan, L3 with D3)",
        )
        def conc_membrane(b, t, x, m, ch, j):
            X = b.fixed_charge[m]
            ct = counter_ions(m)
            co = co_ions(m)
            cb = sum(conc(ch, t, x, k) for k in ct)
            root = X * sqrt(1 + 4 * (cb / X) ** 2)
            if j in ct:
                total = 0.5 * (X + root)
                share = conc(ch, t, x, j) / (cb + tiny * pyunits.mol / pyunits.m**3)
            else:
                # co-ion total C_ct - X, written without cancellation
                total = 2 * cb**2 / (X + root)
                cbo = sum(conc(ch, t, x, k) for k in co)
                share = conc(ch, t, x, j) / (cbo + tiny * pyunits.mol / pyunits.m**3)
            return total * share

        # ---------------- transport numbers (L4) ----------------
        salt_only = self.config.iem_transport_ions == IEMTransportIons.salt_ions

        def tn_ions(m):
            """Ions over which the transport numbers of membrane m are taken."""
            if salt_only and m in _MONOPOLAR:
                return ("Na_+", "Cl_-")
            return _IONS

        @self.Expression(
            time,
            xdom,
            self.face_set,
            self.ion_set,
            doc="Transport number from the concentrations at one face",
        )
        def trans_num_face(b, t, x, m, ch, j):
            ions = tn_ions(m)
            if j not in ions:
                return 0
            num = {
                k: b.charge[k] ** 2
                * b.diffusivity_membrane[t, x, m, k]
                * b.conc_membrane[t, x, m, ch, k]
                for k in ions
            }
            return num[j] / sum(num.values())

        @self.Expression(
            time,
            xdom,
            self.monopolar_set,
            self.ion_set,
            doc="Transport number from the face-average concentrations",
        )
        def trans_num_avg(b, t, x, m, j):
            an, ca = _ANODE_SIDE[m], _CATHODE_SIDE[m]
            ions = tn_ions(m)
            if j not in ions:
                return 0
            num = {
                k: b.charge[k] ** 2
                * b.diffusivity_membrane[t, x, m, k]
                * 0.5
                * (b.conc_membrane[t, x, m, an, k] + b.conc_membrane[t, x, m, ca, k])
                for k in ions
            }
            return num[j] / sum(num.values())

        use_face = (
            self.config.transport_number_basis == TransportNumberBasis.channel_face
        )

        use_salt_face = (
            self.config.transport_number_basis == TransportNumberBasis.salt_face
        )
        self.coion_availability_conc = Param(
            initialize=10,
            mutable=True,
            units=pyunits.mol / pyunits.m**3,
            doc="Half-saturation concentration of the product-channel co-ion "
            "leak (transport_number_basis = salt_face)",
        )
        _PRODUCT = {"AEM": "acid", "CEM": "base"}

        def tnum_salt_face(t, x, m, j):
            ct, co = counter_ions(m), co_ions(m)
            if j in ct:
                return self.trans_num_face[t, x, m, "salt", j]
            p = _PRODUCT[m]
            t_co = sum(self.trans_num_face[t, x, m, "salt", k] for k in co)
            wts = {
                k: self.charge[k] ** 2
                * self.diffusivity_membrane[t, x, m, k]
                * self.conc_membrane[t, x, m, p, k]
                for k in co
            }
            c_co = sum(conc(p, t, x, k) for k in co)
            avail = c_co / (c_co + self.coion_availability_conc)
            eps = 1e-30 * pyunits.m**2 / pyunits.s * pyunits.mol / pyunits.m**3
            return t_co * avail * (wts[j] + 0.5 * eps) / (sum(wts.values()) + eps)

        def tnum(t, x, m, ch, j):
            """Transport number of j in monopolar m as seen by channel ch."""
            if use_salt_face:
                return tnum_salt_face(t, x, m, j)
            if use_face:
                return self.trans_num_face[t, x, m, ch, j]
            return self.trans_num_avg[t, x, m, j]

        # ---------------- monopolar membrane fluxes (P-L7) ----------------
        @self.Expression(
            time,
            xdom,
            self.monopolar_set,
            self.ion_set,
            doc="Diffusive ion flux, anode->cathode positive",
        )
        def flux_diffusion(b, t, x, m, j):
            an, ca = _ANODE_SIDE[m], _CATHODE_SIDE[m]
            return (
                -b.diffusivity_membrane[t, x, m, j]
                * (b.conc_membrane[t, x, m, ca, j] - b.conc_membrane[t, x, m, an, j])
                / b.membrane_thickness[m]
            )

        @self.Expression(
            time,
            xdom,
            self.face_set,
            self.ion_set,
            doc="Migration ion flux through a monopolar membrane as seen by the "
            "channel at that face, anode->cathode positive",
        )
        def flux_migration(b, t, x, m, ch, j):
            if m not in _MONOPOLAR:
                return 0 * pyunits.mol / pyunits.m**2 / pyunits.s
            return tnum(t, x, m, ch, j) * b.current_density[t] / (b.charge[j] * F)

        @self.Expression(
            time,
            xdom,
            self.face_set,
            self.ion_set,
            doc="Total ion flux through a monopolar membrane as seen by the "
            "channel at that face",
        )
        def flux_ion(b, t, x, m, ch, j):
            if m not in _MONOPOLAR:
                return 0 * pyunits.mol / pyunits.m**2 / pyunits.s
            return b.flux_diffusion[t, x, m, j] + b.flux_migration[t, x, m, ch, j]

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
            self.face_set,
            doc="Water flux through a monopolar membrane as seen by the channel "
            "at that face: electro-osmosis + osmosis, anode->cathode positive",
        )
        def flux_water(b, t, x, m, ch):
            if m not in _MONOPOLAR:
                return 0 * pyunits.mol / pyunits.m**2 / pyunits.s
            an, ca = _ANODE_SIDE[m], _CATHODE_SIDE[m]
            eosm = sum(b.hydration_number[j] * b.flux_ion[t, x, m, ch, j] for j in _IONS)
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
                * cco
                / (b.membrane_thickness[lay] * smooth_max(2 * tstar - 1, 1e-3, 1e-5))
            )

        bulk_ilim = self.config.bpm_limiting_current == BPMLimitingCurrent.bulk_salt

        @self.Expression(time, xdom, doc="BPM limiting current")
        def bpm_limiting_current(b, t, x):
            if bulk_ilim:
                c_na = 0.5 * (conc("acid", t, x, "Na_+") + conc("base", t, x, "Na_+"))
                l_bpm = b.membrane_thickness["AEL"] + b.membrane_thickness["CEL"]
                return pyunits.convert(
                    b.diffusivity_channel_salt["salt"]
                    * b.diffusivity_temperature_factor[t, x]
                    * F
                    * c_na
                    / (l_bpm / 2),
                    to_units=pyunits.A / pyunits.m**2,
                )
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
                b.diffusivity_membrane[t, x, "AEL", "Na_+"]
                * b.conc_membrane[t, x, "AEL", "base", "Na_+"]
            )
            wcl = (
                b.diffusivity_membrane[t, x, "CEL", "Cl_-"]
                * b.conc_membrane[t, x, "CEL", "acid", "Cl_-"]
            )
            eps = 1e-30 * pyunits.m**2 / pyunits.s * pyunits.mol / pyunits.m**3
            return (wna + 0.5 * eps) / (wna + wcl + eps)

        culcasi = self.config.bpm_salt_split == BPMSaltSplit.culcasi

        @self.Expression(
            time,
            xdom,
            self.bpm_layer_set,
            self.ion_set,
            doc="Salt-ion flux across the BPM from base to acid (anode->cathode "
            "positive) as seen by the channel facing the layer",
        )
        def flux_bpm(b, t, x, lay, j):
            ts = b.bpm_salt_trans_num[t, x]
            i_f = b.current_density[t] / F
            if culcasi:
                c = b.bpm_coion_fraction
                # counter-ion of the AEL is Cl-, of the CEL Na+
                na = c if lay == "AEL" else 1 - c
            else:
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
            self.bpm_layer_set,
            doc="Water flux across the BPM from base to acid (electro-osmosis "
            "of leaked salt + osmosis) as seen by the channel facing the layer",
        )
        def flux_water_bpm(b, t, x, lay):
            lp_bpm = 1 / (1 / lp(t, x, "AEL") + 1 / lp(t, x, "CEL"))
            eosm = sum(b.hydration_number[j] * b.flux_bpm[t, x, lay, j] for j in _IONS)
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
                return b.flux_ion[t, x, "AEM", "salt", j] - b.flux_ion[t, x, "CEM", "salt", j]
            if ch == "base":
                f = b.flux_ion[t, x, "CEM", "base", j] - b.flux_bpm[t, x, "AEL", j]
                if j == "OH_-":
                    f = f + b.bpm_water_splitting[t, x]
                return f
            f = b.flux_bpm[t, x, "CEL", j] - b.flux_ion[t, x, "AEM", "acid", j]
            if j == "H_+":
                f = f + b.bpm_water_splitting[t, x]
            return f

        @self.Expression(
            time, xdom, self.channel_set, doc="Net water flux into a channel"
        )
        def flux_water_into_channel(b, t, x, ch):
            if ch == "salt":
                return b.flux_water[t, x, "AEM", "salt"] - b.flux_water[t, x, "CEM", "salt"]
            if ch == "base":
                return (
                    b.flux_water[t, x, "CEM", "base"]
                    - b.flux_water_bpm[t, x, "AEL"]
                    - 0.5 * b.bpm_water_splitting[t, x]
                )
            return (
                b.flux_water_bpm[t, x, "CEL"]
                - b.flux_water[t, x, "AEM", "acid"]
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
                    (ch_ - coh) ** 2 + 4 * b.water_ionization_constant / c0**2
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
            doc="Areal resistance of a monopolar membrane (Ledingham 2024 Eq 23)",
        )
        def resistance_membrane(b, t, x, m):
            return pyunits.convert(
                _layer_resistance(
                    b.membrane_thickness[m],
                    b.conductivity_membrane_face[t, x, m, _ANODE_SIDE[m]],
                    b.conductivity_membrane_face[t, x, m, _CATHODE_SIDE[m]],
                ),
                to_units=pyunits.ohm * pyunits.m**2,
            )

        has_tr = self.config.has_bpm_transition_resistance
        _C0 = pyunits.mol / pyunits.m**3  # keeps sqrt() dimensionless
        # Strathmann et al. (1997) Eqs 1-5: the transition region holds only
        # water-ionization H+ and OH- (C = sqrt(K_w) each), so
        # R_tr = 2l / kappa_tr, kappa_tr = F^2/(RT) (D_H + D_OH) sqrt(K_w).
        # Written here inside the RT/F^2 bracket of Eq 28 as 2l/(D sqrt(K_w)).
        transition = (
            self.bpm_transition_thickness
            / (
                (self.diffusivity_solution["H_+"] + self.diffusivity_solution["OH_-"])
                * sqrt(self.water_ionization_constant / _C0**2)
                * _C0
            )
            if has_tr
            else 0 * pyunits.m**2 * pyunits.s / pyunits.mol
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
                    / (b.diffusivity_membrane[t, x, "AEL", "OH_-"] * b.fixed_charge["AEL"])
                    + b.membrane_thickness["CEL"]
                    / (b.diffusivity_membrane[t, x, "CEL", "H_+"] * b.fixed_charge["CEL"])
                    + transition / b.diffusivity_temperature_factor[t, x]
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
                t_mem = sum(tnum(t, x, m, ch, k) for k in ct)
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

        @self.Expression(time, xdom, doc="Areal resistance of one triplet")
        def resistance_triplet(b, t, x):
            return (
                sum(b.resistance_membrane[t, x, m] for m in _MONOPOLAR)
                + b.resistance_bpm[t, x]
                + sum(b.resistance_solution[t, x, ch] for ch in _CHANNELS)
                + sum(b.resistance_dbl[t, x, m, ch] for (m, ch) in _FACES)
            )

        @self.Expression(time, xdom, doc="Stack areal resistance R_cell (L9)")
        def resistance_cell(b, t, x):
            return b.num_triplets * b.resistance_triplet[t, x] + 2 * (
                b.resistance_cem_ers[t, x]
                + pyunits.convert(
                    b.shadow_factor
                    * b.spacer_thickness
                    / (b.ers_conductivity * b.ers_conductivity_temperature_factor[t, x]),
                    to_units=pyunits.ohm * pyunits.m**2,
                )
            )

        # ---------------- potentials (L10-L11) ----------------
        def _rt_f(t, x):
            return pyunits.convert(R * _temperature(t, x) / F, to_units=pyunits.V)

        @self.Expression(
            time, xdom, self.monopolar_set, doc="Monopolar membrane potential E_m"
        )
        def potential_membrane(b, t, x, m):
            ct = counter_ions(m)
            c_src = sum(conc("salt", t, x, k) for k in ct)
            dest = "acid" if m == "AEM" else "base"
            c_dest = sum(conc(dest, t, x, k) for k in ct)
            return (
                (2 * b.permselectivity[m] - 1)
                * _rt_f(t, x)
                * log(
                    (c_dest + tiny * pyunits.mol / pyunits.m**3)
                    / (c_src + tiny * pyunits.mol / pyunits.m**3)
                )
            )

        @self.Expression(time, xdom, doc="BPM potential from the pH difference")
        def potential_bpm(b, t, x):
            return _rt_f(t, x) * log(
                (
                    conc("acid", t, x, "H_+") * conc("base", t, x, "OH_-")
                    + 1e-30 * pyunits.mol**2 / pyunits.m**6
                )
                / b.water_ionization_constant
            )

        @self.Expression(time, xdom, doc="Local membrane voltage V_m (L10)")
        def voltage_membrane_x(b, t, x):
            return b.num_triplets * (
                sum(b.potential_membrane[t, x, m] for m in _MONOPOLAR)
                + b.potential_bpm[t, x]
            )

        @self.Expression(time, xdom, doc="Local V_cell = R_cell*i + V_t")
        def voltage_cell_x(b, t, x):
            return (
                pyunits.convert(
                    b.resistance_cell[t, x] * b.current_density[t], to_units=pyunits.V
                )
                + b.thermal_voltage
            )

        @self.Expression(time, xdom, doc="Local applied voltage (L11)")
        def voltage_applied_x(b, t, x):
            return (
                b.voltage_cell_x[t, x]
                + b.voltage_membrane_x[t, x]
                + b.electrode_voltage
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
            return F * sum(
                b.charge[j] * b.flux_into_channel[t, x, ch, j] for j in _IONS
            )

        @self.Expression(
            time,
            xdom,
            self.channel_set,
            doc="Net charge concentration sum(z*C) of the channel solution",
        )
        def charge_concentration(b, t, x, ch):
            return sum(b.charge[j] * conc(ch, t, x, j) for j in _IONS)

        @self.Expression(
            time,
            xdom,
            self.monopolar_set,
            self.ion_set,
            doc="Ion flux lost inside a monopolar membrane (entering the cathode-"
            "side channel minus leaving the anode-side one); nonzero only "
            "with channel_face transport numbers",
        )
        def membrane_flux_imbalance(b, t, x, m, j):
            return (
                b.flux_ion[t, x, m, _CATHODE_SIDE[m], j]
                - b.flux_ion[t, x, m, _ANODE_SIDE[m], j]
            )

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

        for ch in _CHANNELS:
            getattr(self, ch).release_state(flags[ch], outlvl)

        if not check_optimal_termination(res):
            raise InitializationError(
                f"{self.name} failed to initialize: {res.solver.termination_condition}"
            )
        init_log.info(f"Initialization complete: {idaeslog.condition(res)}")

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
