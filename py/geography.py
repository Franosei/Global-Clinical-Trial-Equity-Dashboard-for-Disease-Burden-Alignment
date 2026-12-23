"""Exact country crosswalk shared by registry locations and reported results."""

from functools import lru_cache
import unicodedata

import pycountry


ALIASES = {
    "czech republic": "CZE", "south korea": "KOR", "republic of korea": "KOR",
    "russia": "RUS", "taiwan": "TWN", "turkey": "TUR", "turkey (turkiye)": "TUR",
    "vietnam": "VNM", "united states of america": "USA", "great britain": "GBR",
    "the bahamas": "BHS", "reunion": "REU", "hong kong sar": "HKG", "macau": "MAC",
    "cote d'ivoire": "CIV", "democratic republic of the congo": "COD", "the gambia": "GMB",
    "burma": "MMR", "palestinian territories": "PSE", "brunei": "BRN",
    "french southern and antarctic lands": "ATF", "holy see": "VAT",
    "curacao": "CUW", "aland islands": "ALA", "micronesia": "FSM", "saint martin": "MAF",
    "bonaire, saint eustatius and saba": "BES",
    # Defunct states (Serbia and Montenegro, Yugoslavia, Netherlands Antilles)
    # and the ambiguous "Virgin Islands" have no single current code and stay unmapped.
}


@lru_cache(maxsize=2048)
def country_code(label: str | None) -> str | None:
    if not label:
        return None
    value = " ".join(label.split())
    if len(value) < 3:
        return None
    alias = "".join(char for char in unicodedata.normalize("NFKD", value.casefold())
                    if not unicodedata.combining(char))
    alias = alias.replace("’", "'").replace("‘", "'")
    if alias in ALIASES:
        return ALIASES[alias]
    try:
        return pycountry.countries.lookup(value).alpha_3
    except LookupError:
        return None
