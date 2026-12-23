"""
Reference tables shared by every step of the pipeline.

Every CHOICE lives here, in the open, rather than buried in the logic. This is
deliberate: each of these tables is arguable, and anyone who wants to contest
the result should be able to see exactly what was decided, and change it,
without reading a line of analysis code.
"""

# =============================================================================
# 1. Country centroids and macro-region, by ISO3 code
# =============================================================================
# Where each country sits, and which region it belongs to.
#
# AFND records a country, not a sampling point, so these are approximate
# centroids: studies from one country collapse onto one coordinate and one
# distance. The main spatial imprecision of the analysis.

COORD = {
    'ARE': (24.0, 54.0, 'Middle East'),      'ARG': (-34.0, -64.0, 'America'),
    'ARM': (40.2, 45.0, 'Middle East'),      'ASM': (-14.3, -170.7, 'Oceania'),
    'AUS': (-25.0, 134.0, 'Oceania'),        'AUT': (47.5, 14.5, 'Europe'),
    'BGR': (42.7, 25.5, 'Europe'),           'BOL': (-17.0, -65.0, 'America'),
    'BRA': (-10.0, -52.0, 'America'),        'CHE': (46.8, 8.2, 'Europe'),
    'CHL': (-35.0, -71.0, 'America'),        'CHN': (35.0, 105.0, 'East Asia'),
    'CMR': (6.0, 12.5, 'Africa'),            'COK': (-21.2, -159.8, 'Oceania'),
    'COL': (4.0, -73.0, 'America'),          'CPV': (16.0, -24.0, 'Africa'),
    'CRI': (10.0, -84.0, 'America'),         'CUB': (21.5, -79.5, 'America'),
    'CZE': (49.8, 15.5, 'Europe'),           'DEU': (51.0, 10.0, 'Europe'),
    'DZA': (28.0, 2.6, 'Africa'),            'ECU': (-1.4, -78.5, 'America'),
    'ENG': (52.5, -1.5, 'Europe'),           'ESP': (40.3, -3.7, 'Europe'),
    'ETH': (9.1, 40.5, 'Africa'),            'FIN': (64.0, 26.0, 'Europe'),
    'FJI': (-17.8, 178.0, 'Oceania'),        'FRA': (46.6, 2.5, 'Europe'),
    'GBR': (54.0, -2.5, 'Europe'),           'GEO': (42.3, 43.4, 'Middle East'),
    'GHA': (7.9, -1.0, 'Africa'),            'GNB': (12.0, -15.0, 'Africa'),
    'GRC': (39.0, 22.0, 'Europe'),           'HKG': (22.3, 114.2, 'East Asia'),
    'HRV': (45.2, 15.5, 'Europe'),           'IDN': (-2.5, 118.0, 'Southeast Asia'),
    'IND': (22.0, 79.0, 'South Asia'),       'IRL': (53.2, -8.0, 'Europe'),
    'IRN': (32.0, 53.0, 'Middle East'),      'ISR': (31.5, 35.0, 'Middle East'),
    'ITA': (42.8, 12.6, 'Europe'),           'JPN': (36.0, 138.0, 'East Asia'),
    'KEN': (0.5, 37.9, 'Africa'),            'KIR': (1.4, 173.0, 'Oceania'),
    'KOR': (36.5, 127.8, 'East Asia'),       'KOS': (42.6, 20.9, 'Europe'),
    'LBN': (33.9, 35.8, 'Middle East'),      'LBY': (27.0, 17.0, 'Africa'),
    'LKA': (7.6, 80.7, 'South Asia'),        'MAR': (32.0, -6.0, 'Africa'),
    'MEX': (23.6, -102.5, 'America'),        'MKD': (41.6, 21.7, 'Europe'),
    'MLI': (17.6, -4.0, 'Africa'),           'MNG': (46.9, 103.8, 'East Asia'),
    'MYS': (4.2, 102.0, 'Southeast Asia'),   'NCL': (-21.3, 165.5, 'Oceania'),
    'NIC': (12.9, -85.2, 'America'),         'NIR': (54.7, -6.7, 'Europe'),
    'NLD': (52.2, 5.5, 'Europe'),            'NOR': (64.0, 12.0, 'Europe'),
    'NRU': (-0.53, 166.9, 'Oceania'),        'NZL': (-41.0, 174.0, 'Oceania'),
    'OMN': (21.0, 57.0, 'Middle East'),      'PAK': (30.0, 69.5, 'South Asia'),
    'PAN': (8.5, -80.0, 'America'),          'PER': (-9.2, -75.0, 'America'),
    'PHL': (12.9, 122.0, 'Southeast Asia'),  'PNG': (-6.3, 144.0, 'Oceania'),
    'POL': (52.0, 19.5, 'Europe'),           'PRT': (39.5, -8.0, 'Europe'),
    'PRY': (-23.4, -58.4, 'America'),        'RUS': (60.0, 90.0, 'Central Asia'),
    'RWA': (-2.0, 29.9, 'Africa'),           'SAU': (24.0, 45.0, 'Middle East'),
    'SDN': (15.6, 30.2, 'Africa'),           'SEN': (14.5, -14.5, 'Africa'),
    'SGP': (1.35, 103.8, 'Southeast Asia'),  'SRB': (44.0, 20.9, 'Europe'),
    'STP': (0.2, 6.6, 'Africa'),             'SWE': (62.0, 15.0, 'Europe'),
    'THA': (15.0, 101.0, 'Southeast Asia'),  'TKL': (-9.2, -171.8, 'Oceania'),
    'TON': (-21.2, -175.2, 'Oceania'),       'TUN': (34.0, 9.5, 'Africa'),
    'TWN': (23.7, 121.0, 'East Asia'),       'UGA': (1.4, 32.3, 'Africa'),
    'USA': (39.8, -98.6, 'America'),         'VEN': (7.0, -66.0, 'America'),
    'VNM': (16.0, 107.8, 'Southeast Asia'),  'WSM': (-13.8, -172.1, 'Oceania'),
    'ZAF': (-29.0, 24.7, 'Africa'),          'ZWE': (-19.0, 29.9, 'Africa'),
}

# =============================================================================
# 2. Diaspora filter
# =============================================================================
# Which ethnicity labels count as indigenous in each region.
#
# AFND samples where people live now, not where their ancestors migrated.
# "USA Caucasian" is a population of European ancestry measured at American
# coordinates: giving it the American migration distance would be a 10 000 km
# error. A study is kept only when its AFND ethnicity annotation matches the
# indigenous ancestry of the sampling region.
#
# Removes 321 of 1 198 studies, mostly European and Asian diasporas in the
# United States, Brazil and Australia. The heaviest single choice here, written
# as an explicit list so it can be read rather than reasoned about.

INDIGENOUS_ETHNICITIES = {
    'Africa':         ['Arab', 'Berber', 'Black', 'Caucasoid'],
    'America':        ['Amerindian'],
    'Central Asia':   ['Caucasoid', 'Siberian'],
    'East Asia':      ['Asian', 'Oriental'],
    'Europe':         ['Caucasoid'],
    'Middle East':    ['Arab', 'Caucasoid', 'Kurd', 'Persian'],
    'Oceania':        ['Aust. Aboriginal', 'Melanesian', 'Micronesian', 'Polynesian'],
    'South Asia':     ['Asian'],
    'Southeast Asia': ['Asian', 'Austronesian', 'Oriental'],
}

# =============================================================================
# 3. Named exclusions, two cases, each with its reason
# =============================================================================
# Two studies removed one by one, with the reason beside each.
NAMED_EXCLUSIONS = {
    # Duplicate: AFND holds the same cohort twice, as "Uro" and as "Uros".
    # "Uro" is kept; without this these individuals would be weighted twice.
    "Peru Titikaka Lake Uros": ["A", "B", "C", "DRB1"],
    # Incomplete typing: 3 DRB1 alleles reported for 86 individuals. The other
    # three loci of the same study look normal and are kept.
    "Singapore SGVP. Indian INS": ["DRB1"],
}

# =============================================================================
# 4. Migration route
# =============================================================================
# The route: origin, waypoints, and which of them each region uses.
#
# Origin and obligatory waypoints from Ramachandran et al., PNAS 2005,
# 102:15942-7, who established the linear decline of heterozygosity with
# distance travelled using 783 autosomal microsatellites.
#
# Their stated reason for the waypoints is maritime: distances are corrected
# "taking into account the belief that until recently humans did not generally
# cross large bodies of water while migrating".
#
# Balkhash and Baikal are ADDED here. A waypoint constrains which places the
# route passes through, not what the geodesic does between them, so nothing in
# the original scheme stops the Cairo to Anadyr leg from peaking at 77.6 N over
# the Arctic Ocean. With these two stops it peaks at 65.3 N and crosses
# Siberia. Every American study moves about 1 475 km and each slope flattens by
# roughly 10 %; the result holds either way, so this doubles as a robustness
# check rather than a correction.

ORIGIN = (9.0, 38.0)   # Addis Ababa, (latitude, longitude)

WAYPOINTS = {
    "Cairo":         (30.0, 31.0),
    "Istanbul":      (41.0, 28.0),
    "Phnom Penh":    (11.0, 104.0),
    "Balkhash":      (46.0, 75.0),     # added
    "Baikal":        (52.0, 104.0),    # added
    "Anadyr":        (64.0, 177.0),
    "Prince Rupert": (54.0, -130.0),
}

ROUTE = {
    "Africa":         [],
    "Middle East":    ["Cairo"],
    "South Asia":     ["Cairo"],
    "Central Asia":   ["Cairo"],
    "Europe":         ["Cairo", "Istanbul"],
    "East Asia":      ["Cairo"],
    "Southeast Asia": ["Cairo"],
    "Oceania":        ["Cairo", "Phnom Penh"],
    "America":        ["Cairo", "Balkhash", "Baikal", "Anadyr", "Prince Rupert"],
}

# =============================================================================
# 5. Quality-control thresholds
# =============================================================================
# The four numbers that decide whether a study is usable.
MIN_SAMPLE_SIZE  = 50            # below this, gene diversity is too noisy
FREQUENCY_SUM    = (0.95, 1.05)  # wide enough for rounding, not for gaps
MIN_FIELDS       = 2             # A*01 alone cannot support a diversity measure
