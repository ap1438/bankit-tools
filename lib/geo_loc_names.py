"""
geo_loc_names.py
----------------
Helpers for validating the NCBI ``geo_loc_name`` (formerly ``country``) source
modifier.

NCBI requires the value before the first colon to be an approved geo_loc_name.
Rather than bundle the full ~250-entry INSDC list, this module keeps a small
CURATED set of commonly used names and validates by *format + heuristic*:

  * value is "Prefix" or "Prefix: region, locality"
  * a single space should follow the colon
  * the prefix must NOT look like an organism name (a frequent data-entry bug:
    the organism string pasted into the country field)
  * the prefix is compared against COMMON_GEO_LOC_NAMES; anything outside the
    set is reported as a soft warning ("verify it is an approved NCBI
    geo_loc_name"), not a hard error.

Full authoritative list:
https://www.ncbi.nlm.nih.gov/genbank/collab/country/
"""

import re

# Curated set of common geo_loc_name prefixes (not exhaustive by design).
COMMON_GEO_LOC_NAMES = {
    'Germany', 'Italy', 'Switzerland', 'Slovenia', 'Romania', 'Austria',
    'France', 'Spain', 'Portugal', 'Belgium', 'Netherlands', 'Luxembourg',
    'Poland', 'Czech Republic', 'Slovakia', 'Hungary', 'Croatia', 'Serbia',
    'Bosnia and Herzegovina', 'Bulgaria', 'Greece', 'Denmark', 'Norway',
    'Sweden', 'Finland', 'Estonia', 'Latvia', 'Lithuania', 'Ireland',
    'United Kingdom', 'Iceland', 'Ukraine', 'Russia', 'Turkey', 'Georgia',
    'Armenia', 'Azerbaijan', 'Kazakhstan', 'China', 'Japan', 'South Korea',
    'India', 'Pakistan', 'Iran', 'Israel', 'Morocco', 'Algeria', 'Tunisia',
    'Egypt', 'South Africa', 'USA', 'Canada', 'Mexico', 'Brazil', 'Argentina',
    'Chile', 'Australia', 'New Zealand',
}

# Tokens that indicate the value is actually an organism name, not a location.
_ORGANISM_MARKERS = (' subsp.', ' subsp ', ' sp.', ' var.', ' cv.', ' f. ')
_BINOMIAL_RE = re.compile(r'^[A-Z][a-z]+ [a-z]{3,}')  # e.g. "Arabidopsis halleri"


def split_geo_loc_name(value):
    """Return (prefix, region, had_space_after_colon)."""
    if ':' in value:
        prefix, rest = value.split(':', 1)
        had_space = rest.startswith(' ')
        return prefix.strip(), rest.strip(), had_space
    return value.strip(), '', True


def normalize_geo_loc_name(value):
    """Ensure a single space after the colon: 'Germany:Harz' -> 'Germany: Harz'."""
    prefix, region, _ = split_geo_loc_name(value)
    return f'{prefix}: {region}' if region else prefix


def looks_like_organism(prefix, organism=None):
    """
    True if the geo_loc_name prefix appears to be an organism name rather than
    a country (a common data-entry error).
    """
    p = prefix.strip()
    if organism and p.lower() == organism.strip().lower():
        return True
    if any(m in (' ' + p + ' ') for m in _ORGANISM_MARKERS):
        return True
    # "Genus species" binomial that is not a known geo_loc_name
    if _BINOMIAL_RE.match(p) and p not in COMMON_GEO_LOC_NAMES:
        return True
    return False


def is_common(prefix):
    """True if the prefix is in the curated common-country set."""
    return prefix.strip() in COMMON_GEO_LOC_NAMES
