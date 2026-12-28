"""Study configuration: locations, scenarios and physical constants.

All coordinates are approximate (WGS84, degrees). Gateway locations marked
PLACEHOLDER must be checked against public gateway maps before publication.
"""

# Physical constants
C_KM_S = 299_792.458            # speed of light in vacuum [km/s]
FIBER_SPEED_FACTOR = 2.0 / 3.0  # propagation speed in fiber relative to c
RE_KM = 6378.137                # WGS84 equatorial radius [km]
MU_KM3_S2 = 398_600.4418        # Earth's gravitational parameter [km^3/s^2]

# Ratio of fiber route length to great-circle distance (sensitivity-tested)
KAPPA_DEFAULT = 1.5

# User locations (lat, lon)
CITIES = {
    "Edirne":   (41.68, 26.56),
    "Istanbul": (41.01, 28.98),
    "Izmir":    (38.42, 27.14),
    "Antalya":  (36.90, 30.70),
    "Ankara":   (39.93, 32.86),
    "Trabzon":  (41.00, 39.72),
    "Kars":     (40.60, 43.10),
    "Hakkari":  (37.58, 43.74),
}

# Gateway (ground station) candidates (lat, lon). Status and source of each site;
# coordinates are the municipality/district centre unless stated (exact sites unpublished).
GATEWAYS = {
    # Domestic candidates (S1)
    "Gebze_TR":         (40.80, 29.43),  # candidate domestic site (Istanbul-Kocaeli region);
                                         # no LEO gateway is authorized in Turkiye
    "Ankara_Golbasi_TR": (39.79, 32.81), # Turksat Golbasi teleport (existing GEO teleport,
                                         # turksat.com.tr); candidate host site, not a LEO gateway
    "Erzurum_TR":       (39.90, 41.27),  # HYPOTHETICAL eastern site, no facility documented
    # Foreign candidates (S2)
    "Thessaloniki_GR":  (40.65, 22.86),  # Starlink gateway, Kalochori, PLANNED, in licensing
                                         # (Region of Central Macedonia consultation, 2026)
    "Preveza_GR":       (38.96, 20.75),  # Starlink gateway, PLANNED, in licensing
                                         # (Region of Epirus environment committee, 2026)
    "StaraZagora_BG":   (42.43, 25.63),  # OneWeb SNP (Vivacom), OPERATIONAL since Dec 2023
                                         # (Eutelsat press release)
    # ISL landing (S3)
    "Frankfurt_DE":     (50.11, 8.68),   # gateway co-located with target PoP
}

# Gateway sets per constellation. The bent-pipe scenarios use the best gateway of the set
# at each time step; every gateway is also evaluated alone (scenario "G_<name>") for the
# gateway-location sensitivity analysis.
DOMESTIC_GATEWAYS = ["Gebze_TR", "Ankara_Golbasi_TR", "Erzurum_TR"]

# International exit point for domestic fiber (sensitivity option --via-istanbul): traffic from
# Turkish gateways and, for S4, from Turkish cities is routed city/gateway -> Istanbul -> target.
DOMESTIC_HUB = (41.01, 28.98)  # Istanbul
FOREIGN_GATEWAYS = {
    "starlink": ["Thessaloniki_GR", "Preveza_GR"],
    "oneweb":   ["StaraZagora_BG"],
}

# Destination server / PoP
TARGET_NAME = "Frankfurt"
TARGET = (50.11, 8.68)

SCENARIOS = {
    "S1_domestic_gw": {"type": "bentpipe", "gateways": DOMESTIC_GATEWAYS},
    "S2_foreign_gw":  {"type": "bentpipe", "gateways": FOREIGN_GATEWAYS},  # per constellation
    "S3_isl":         {"type": "isl", "gateway": "Frankfurt_DE"},
    "S4_terrestrial": {"type": "terrestrial"},
}

CONSTELLATIONS = {
    "starlink": {"celestrak_group": "starlink", "alt_range_km": (300.0, 600.0), "isl": True},
    "oneweb":   {"celestrak_group": "oneweb",   "alt_range_km": (1100.0, 1300.0), "isl": False},
}

GW_MIN_ELEV_DEG = 25.0     # minimum elevation at gateways
ISL_MAX_RANGE_KM = 5000.0  # maximum laser link length
ISL_MIN_GRAZING_KM = 80.0  # line of sight must clear the Earth plus this layer
PLANE_RAAN_GAP_DEG = 2.0   # RAAN gap that separates two orbital planes
SHELL_INC_BIN_DEG = 1.0    # inclination bin used to group shells
SHELL_ALT_BIN_KM = 20.0    # altitude bin used to group shells
