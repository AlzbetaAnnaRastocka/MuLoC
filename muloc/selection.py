"""Small helpers for selecting configured analyses."""


def phenotype_applies_to_region(phenotype, region_name):
    """Return true when phenotype should run for this region."""
    regions = phenotype.get("regions")

    if regions is None:
        return True

    return region_name in regions
