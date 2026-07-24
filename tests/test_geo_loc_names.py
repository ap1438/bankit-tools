"""Tests for lib/geo_loc_names.py."""

from lib.geo_loc_names import (split_geo_loc_name, looks_like_organism,
                               is_common, normalize_geo_loc_name,
                               COMMON_GEO_LOC_NAMES)


def test_normalize_geo_loc_name_adds_space():
    assert normalize_geo_loc_name("Germany:Harz") == "Germany: Harz"
    assert normalize_geo_loc_name("Germany: Harz") == "Germany: Harz"
    assert normalize_geo_loc_name("Germany") == "Germany"


def test_split_with_region_and_space():
    prefix, region, had_space = split_geo_loc_name("Germany: Harz, Langelsheim")
    assert prefix == "Germany"
    assert region == "Harz, Langelsheim"
    assert had_space is True


def test_split_without_space_after_colon():
    prefix, region, had_space = split_geo_loc_name("Switzerland:Ticino")
    assert prefix == "Switzerland"
    assert region == "Ticino"
    assert had_space is False


def test_split_no_region():
    prefix, region, had_space = split_geo_loc_name("Germany")
    assert prefix == "Germany"
    assert region == ""


def test_looks_like_organism_binomial():
    # The classic bug: an organism name pasted into the country field.
    assert looks_like_organism("Arabidopsis halleri") is True
    assert looks_like_organism("Arabidopsis halleri subsp. halleri") is True


def test_looks_like_organism_matches_supplied_organism():
    assert looks_like_organism("Germany", organism="Germany") is True  # equal
    assert looks_like_organism("Germany", organism="Arabidopsis halleri") is False


def test_real_countries_not_flagged_as_organisms():
    for c in ("Germany", "Italy", "Switzerland", "Slovenia", "USA"):
        assert looks_like_organism(c) is False


def test_is_common():
    assert is_common("Germany") is True
    assert is_common("Slovenia") is True
    assert is_common("Atlantis") is False


def test_curated_set_covers_submission_countries():
    for c in ("Germany", "Italy", "Switzerland", "Slovenia", "Romania"):
        assert c in COMMON_GEO_LOC_NAMES
