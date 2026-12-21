"""Species normalization for MHC alleles.

Provides a fine-grained species taxonomy with roll-up mappings
to MHC species categories (human, nhp, murine, ungulate, carnivore,
other_mammal, bird, fish, other_vertebrate).

Ported from presto/data/vocab.py.
"""

from __future__ import annotations

import re
from typing import Any, Dict, Optional, Tuple

import mhcgnomes

# MHC species categories
MHC_SPECIES_CATEGORIES = [
    "human",
    "nhp",
    "murine",
    "ungulate",
    "carnivore",
    "other_mammal",
    "bird",
    "fish",
    "other_vertebrate",
]

# Fine-grained species
FINE_SPECIES = [
    # Primates
    "human",
    "macaque",
    "chimpanzee",
    "gorilla",
    "orangutan",
    "baboon",
    "other_nhp",
    # Rodents
    "mouse",
    "rat",
    # Mammals
    "cattle",
    "pig",
    "horse",
    "sheep",
    "goat",
    "dog",
    "cat",
    "rabbit",
    "bat",
    "marsupial",
    "monotreme",
    "cetacean",  # fine-grained, maps to other_mammal
    "other_mammal",
    # Birds
    "chicken",
    "other_bird",
    # Fish
    "salmon",
    "zebrafish",
    "shark",
    "other_fish",
    # Reptiles & amphibians
    "reptile",
    "amphibian",
    # Other
    "other_vertebrate",
    "invertebrate",
    "viruses",
    "bacteria",
    "fungi",
    "archaea",
]

# Keyword patterns checked in order; first match wins.
# IMPORTANT: Order matters! More specific patterns must come before broader ones
# to avoid false positives (e.g., "horseshoe bat" matching "horse").
_SPECIES_PATTERNS: list[Tuple[Tuple[str, ...], str]] = [
    # Human
    (("homo sapiens", "human"), "human"),
    # NHP
    (("chimpanzee", "pan troglodytes", "pan paniscus", "patr-"), "chimpanzee"),
    (("gorilla", "gogo-"), "gorilla"),
    (("orangutan", "pongo", "popy-"), "orangutan"),
    (("baboon", "papio", "paan-"), "baboon"),
    (("macaque", "macaca", "rhesus", "mamu-"), "macaque"),
    (
        (
            "nhp",
            "aotus",
            "night monkey",
            "aona-",
            "cercopithecus",
            "saguinus",
            "callithrix",
            "saimiri",
            "ateles",
            "pithecia",
            "leontopithecus",
            "hylobates",
            "chlorocebus",
            "cercocebus",
            "mandrillus",
            "callicebus",
            "cebus",
            "semnopithecus",
            "alouatta",
            "colobus",
            "lophocebus",
            "rhinopithecus",
            "sapajus",
            "theropithecus",
            "primate",
        ),
        "other_nhp",
    ),
    # Specific rodent/bird disambiguations BEFORE generic rat/pig/camel patterns
    (("guinea pig", "cavia porcellus", "cavia "), "other_mammal"),
    (("naked mole-rat", "naked mole rat", "heterocephalus"), "other_mammal"),
    (("struthio", "ostrich"), "other_bird"),
    # Rodents
    (("mus musculus", "mouse", "c57bl", "balb/c"), "mouse"),
    (("rattus", "rat"), "rat"),
    (("murine", "h2-", "h-2"), "mouse"),
    # Bats — BEFORE horse/dog to avoid "horseshoe bat" → horse, "dogfish" → dog
    (
        (
            "bat",
            "chiroptera",
            "rhinolophus",
            "pteropus",
            "myotis",
            "eptesicus",
            "pipistrellus",
            "miniopterus",
            "rousettus",
            "desmodus",
            "artibeus",
            "carollia",
            "phyllostomus",
            "hipposideros",
            "noctilio",
            "tadarida",
            "molossus",
        ),
        "bat",
    ),
    # Monotremes — BEFORE duck/bird to avoid "duck-billed platypus" → bird
    (("ornithorhynchus", "platypus", "tachyglossus", "echidna", "monotreme"), "monotreme"),
    # Marsupials
    (
        (
            "marsupial",
            "monodelphis",
            "didelphis",
            "opossum",
            "macropus",
            "kangaroo",
            "wallaby",
            "phascolarctos",
            "koala",
            "sarcophilus",
            "devil",
            "vombatus",
            "wombat",
            "petaurus",
            "dasyurus",
            "antechinus",
            "potoroidae",
            "sminthopsis",
            "notamacropus",
            "wallabia",
        ),
        "marsupial",
    ),
    # Sharks and rays — BEFORE dog/fish to avoid "dogfish" → dog
    (
        (
            "shark",
            "chondrichthyes",
            "squalus",
            "carcharhinus",
            "carcharodon",
            "rhincodon",
            "triakis",
            "ginglymostoma",
            "heterodontus",
            "scyliorhinus",
            "chiloscyllium",
            "leucoraja",
            "rostroraja",
            "raja",
            "pristis",
            "callorhinchus",
            "hydrolagus",
            "dogfish",
        ),
        "shark",
    ),
    # Mammals (ungulates, carnivores, cetaceans)
    (
        ("bos taurus", "bos ", "bovine", "cow", "cattle", "bola-", "bos grunniens", "bubalus"),
        "cattle",
    ),
    (("sus scrofa", "sus ", "porcine", "pig", "swine", "sla-", "phacochoerus", "warthog"), "pig"),
    (("equus", "equine", "horse", "ela-", "donkey"), "horse"),
    (("ovis", "ovine", "sheep", "ola-"), "sheep"),
    (("capra", "caprine", "goat"), "goat"),
    (("cervus", "odocoileus", "deer", "elk", "moose", "alces"), "other_mammal"),
    (("camelus", "camelid", "llama", "lama ", "vicugna", "alpaca"), "other_mammal"),
    (("bison",), "cattle"),
    (("canis lupus", "canis ", "canine", "dog", "dla-", "cuon", "lycaon", "vulpes", "fox", "dhole"), "dog"),
    (("felis", "feline", "cat"), "cat"),
    (("rabbit", "oryctolagus"), "rabbit"),
    (
        (
            "phoca",
            "seal",
            "sea lion",
            "zalophus",
            "halichoerus",
            "neomonachus",
            "pinniped",
            "mustela",
            "ferret",
            "mink",
            "neovison",
            "neogale",
            "ursus",
            "bear",
            "ailuropoda",
            "panda",
        ),
        "other_mammal",
    ),
    (
        (
            "whale",
            "dolphin",
            "porpoise",
            "cetacea",
            "cetacean",
            "balaenoptera",
            "eubalaena",
            "megaptera",
            "kogia",
            "tursiops",
            "delphinus",
            "stenella",
            "steno",
            "grampus",
            "globicephala",
            "lagenorhynchus",
            "cephalorhynchus",
            "mesoplodon",
            "ziphius",
            "orcinus",
            "orca",
            "delphinapterus",
            "beluga",
            "eschrichtius",
            "hyperoodon",
            "inia",
            "lipotes",
            "monodon",
            "narwhal",
            "neophocaena",
            "phocoena",
            "pontoporia",
        ),
        "cetacean",
    ),
    (("mammal",), "other_mammal"),
    # Birds
    (("gallus", "chicken", "gaga-"), "chicken"),
    (
        (
            "duck",
            "turkey",
            "quail",
            "bird",
            "avian",
            "aves",
            "falcon",
            "eagle",
            "hawk",
            "owl",
            "penguin",
            "parrot",
            "pigeon",
            "sparrow",
            "finch",
            "warbler",
            "passeriformes",
            "anseriformes",
            "anas ",
            "taeniopygia",
            "ficedula",
            "parus",
            "corvus",
            "sturnus",
            "turdus",
            "passer",
            "columba",
            "struthio",
            "meleagris",
            "coturnix",
            "spheniscus",
        ),
        "other_bird",
    ),
    # Pathogens
    (
        (
            "virus",
            "viral",
            "influenza",
            "sars",
            "cov",
            "hiv",
            "hcv",
            "hbv",
            "ebv",
            "cmv",
            "hsv",
            "vzv",
            "htlv",
            "dengue",
            "zika",
            "ebola",
            "measles",
            "hepatitis",
            "retrovirus",
            "coronavirus",
            "adenovirus",
            "papillomavirus",
            "herpes",
            "vaccinia",
            "poxvirus",
            "flavivirus",
            "paramyxovirus",
            "orthomyxovirus",
            "phage",
            "bacteriophage",
        ),
        "viruses",
    ),
    (
        (
            "mycobacterium",
            "tuberculosis",
            "escherichia",
            "e. coli",
            "staphylococcus",
            "streptococcus",
            "salmonella",
            "clostridium",
            "listeria",
            "helicobacter",
            "chlamydia",
            "borrelia",
            "treponema",
            "pseudomonas",
            "bacillus",
            "legionella",
            "neisseria",
            "rickettsia",
            "bartonella",
            "bacterium",
            "bacteria",
            "bacterial",
        ),
        "bacteria",
    ),
    (
        (
            "candida",
            "aspergillus",
            "cryptococcus",
            "coccidioides",
            "histoplasma",
            "blastomyces",
            "saccharomyces",
            "yeast",
            "fungus",
            "fungi",
            "fungal",
            "pneumocystis",
            "trichophyton",
        ),
        "fungi",
    ),
    (
        ("archaea", "archaeal", "methanobacterium", "halobacterium", "sulfolobus", "thermococcus"),
        "archaea",
    ),
    # Fish (after bacteria so "salmonella" doesn't match "salmon")
    (("salmo salar", "salmo ", "salmon", "trout", "oncorhynchus"), "salmon"),
    (("danio", "zebrafish"), "zebrafish"),
    (
        (
            "*fish",
            "pisces",
            "teleost",
            "actinopterygii",
            "oryzias",
            "medaka",
            "gasterosteus",
            "stickleback",
            "gadus",
            "cod",
            "cyprinus",
            "carp",
            "oreochromis",
            "tilapia",
            "ictalurus",
            "catfish",
            "takifugu",
            "fugu",
            "tetraodon",
            "esox",
            "pike",
        ),
        "other_fish",
    ),
    # Reptiles
    (
        (
            "reptile",
            "reptilia",
            "squamata",
            "lacertilia",
            "serpentes",
            "lizard",
            "snake",
            "gecko",
            "iguana",
            "anolis",
            "pogona",
            "varanus",
            "sphenodon",
            "tuatara",
            "alligator",
            "crocodile",
            "crocodylus",
            "gavialis",
            "caiman",
            "crocodylia",
            "turtle",
            "tortoise",
            "testudines",
            "chelonia",
            "chrysemys",
            "trachemys",
            "gopherus",
            "terrapene",
        ),
        "reptile",
    ),
    # Amphibians
    (
        (
            "amphibian",
            "amphibia",
            "frog",
            "toad",
            "xenopus",
            "rana",
            "bufo",
            "salamander",
            "newt",
            "axolotl",
            "ambystoma",
            "caecilian",
            "anura",
            "caudata",
            "gymnophiona",
            "lithobates",
            "nanorana",
            "pelophylax",
        ),
        "amphibian",
    ),
    # Catch-all vertebrate
    (("vertebrate",), "other_vertebrate"),
    # Invertebrates
    (
        (
            "drosophila",
            "insect",
            "arthropod",
            "arachnid",
            "mosquito",
            "tick",
            "worm",
            "nematode",
            "mollusk",
            "caenorhabditis",
            "c. elegans",
            "invertebrate",
            "schistosoma",
            "plasmodium",
            "toxoplasma",
            "leishmania",
            "trypanosoma",
            "parasite",
        ),
        "invertebrate",
    ),
]

FINE_SPECIES_SET = set(FINE_SPECIES)

# Fine → MHC species category
FINE_TO_MHC_SPECIES: Dict[str, Optional[str]] = {
    "human": "human",
    "macaque": "nhp",
    "chimpanzee": "nhp",
    "gorilla": "nhp",
    "orangutan": "nhp",
    "baboon": "nhp",
    "other_nhp": "nhp",
    "mouse": "murine",
    "rat": "murine",
    "cattle": "ungulate",
    "pig": "ungulate",
    "horse": "ungulate",
    "sheep": "ungulate",
    "goat": "ungulate",
    "dog": "carnivore",
    "cat": "carnivore",
    "rabbit": "other_mammal",
    "bat": "other_mammal",
    "marsupial": "other_mammal",
    "monotreme": "other_mammal",
    "cetacean": "other_mammal",
    "other_mammal": "other_mammal",
    "chicken": "bird",
    "other_bird": "bird",
    "salmon": "fish",
    "zebrafish": "fish",
    "shark": "fish",
    "other_fish": "fish",
    "reptile": "other_vertebrate",
    "amphibian": "other_vertebrate",
    "other_vertebrate": "other_vertebrate",
}
# Non-animal categories → None
for _fs in FINE_SPECIES:
    if _fs not in FINE_TO_MHC_SPECIES:
        FINE_TO_MHC_SPECIES[_fs] = None

# Canonical Latin names for each fine-grained species
LATIN_NAMES: Dict[str, str] = {
    "human": "Homo sapiens",
    "macaque": "Macaca mulatta",
    "chimpanzee": "Pan troglodytes",
    "gorilla": "Gorilla gorilla",
    "orangutan": "Pongo pygmaeus",
    "baboon": "Papio anubis",
    "mouse": "Mus musculus",
    "rat": "Rattus norvegicus",
    "cattle": "Bos taurus",
    "pig": "Sus scrofa",
    "horse": "Equus caballus",
    "sheep": "Ovis aries",
    "goat": "Capra hircus",
    "dog": "Canis lupus familiaris",
    "cat": "Felis catus",
    "rabbit": "Oryctolagus cuniculus",
    "chicken": "Gallus gallus",
    "salmon": "Salmo salar",
    "zebrafish": "Danio rerio",
}


def _word_match(keyword: str, text: str) -> bool:
    """Match a keyword in text using word-boundary-aware logic.

    - Keywords ending with a space or hyphen are matched as prefixes (substring).
    - Keywords starting with ``*`` are matched as word suffixes
      (e.g., ``*fish`` matches "rockfish", "swordfish", "fish").
    - All other keywords are matched as whole words using regex word boundaries,
      preventing false positives like "horse" matching "horseshoe".
    """
    if keyword.startswith("*"):
        # Suffix match: the word must end with this
        suffix = keyword[1:]
        return bool(re.search(re.escape(suffix) + r"\b", text))
    if keyword.endswith((" ", "-")):
        # Explicit prefix match (the trailing char is intentional); anchor at a
        # word boundary so e.g. "sus " only matches Sus and not the "-sus "
        # tail of "cynoglossus semilaevis".
        return bool(re.search(r"\b" + re.escape(keyword), text))
    # Use word boundary matching
    return bool(re.search(r"\b" + re.escape(keyword) + r"\b", text))


def normalize_species(raw: Optional[str]) -> Optional[str]:
    """Normalize a species string to a fine-grained category.

    Returns None if unrecognizable.
    """
    if raw is None:
        return None
    s = str(raw).strip().lower()
    if not s:
        return None
    if s in FINE_SPECIES_SET:
        return s
    for keywords, label in _SPECIES_PATTERNS:
        if any(_word_match(kw, s) for kw in keywords):
            return label
    return None


# Authoritative mhcgnomes Species.clade -> 9-class MHC species category
_CLADE_TO_MHC_SPECIES: Dict[str, str] = {
    "human": "human",
    "nhp": "nhp",
    "murine": "murine",
    "ungulate": "ungulate",
    "carnivore": "carnivore",
    "bat": "other_mammal",
    "marsupial": "other_mammal",
    "monotreme": "other_mammal",
    "cetacean": "other_mammal",
    "other_mammal": "other_mammal",
    "bird": "bird",
    "bony_fish": "fish",
    "lobe_finned_fish": "fish",
    "shark_ray": "fish",
    "jawless_fish": "fish",
    "reptile": "other_vertebrate",
    "amphibian": "other_vertebrate",
}


def _lookup_mhcgnomes_species(raw: Optional[str]) -> Optional[Any]:
    """Resolve *raw* to an ``mhcgnomes.Species`` when available.

    Tries the stripped scientific name (dropping UniProt parenthetical common
    names), the two-word Latin binomial, and the raw string itself.
    """
    if not raw:
        return None
    text = str(raw).strip()
    if not text:
        return None
    candidates: list[str] = []
    head = text.split("(", 1)[0].strip()
    if head:
        candidates.append(head)
        parts = head.split()
        if len(parts) >= 2:
            binomial = f"{parts[0]} {parts[1]}"
            if binomial != head:
                candidates.append(binomial)
    if text not in candidates:
        candidates.append(text)
    for candidate in candidates:
        sp = mhcgnomes.Species.get(candidate)
        if sp is not None:
            return sp
    return None


def get_species_clade(raw: Optional[str]) -> Optional[str]:
    """Return the verified vertebrate clade from ``mhcgnomes.Species.clade``.

    Examples: ``"human"``, ``"nhp"``, ``"murine"``, ``"ungulate"``,
    ``"carnivore"``, ``"bat"``, ``"marsupial"``, ``"monotreme"``,
    ``"cetacean"``, ``"other_mammal"``, ``"bird"``, ``"reptile"``,
    ``"amphibian"``, ``"bony_fish"``, ``"lobe_finned_fish"``,
    ``"shark_ray"``, ``"jawless_fish"``.
    Returns ``None`` if *raw* is not in ``mhcgnomes`` or has no single clade.
    """
    sp = _lookup_mhcgnomes_species(raw)
    if sp is None:
        return None
    clade = getattr(sp, "clade", None)
    return str(clade) if clade else None


def get_ncbi_taxid(raw: Optional[str]) -> Optional[int]:
    """Return the verified NCBI Taxonomy ID from ``mhcgnomes.Species.ncbi_taxid``."""
    sp = _lookup_mhcgnomes_species(raw)
    if sp is None:
        return None
    taxid = getattr(sp, "ncbi_taxid", None)
    return int(taxid) if taxid is not None else None


def normalize_mhc_species(raw: Optional[str]) -> Optional[str]:
    """Normalize to 9-class MHC species category.

    Prefers verified vertebrate taxonomy from ``mhcgnomes.Species.clade``
    (preventing substring false positives such as "Cattle egret" -> ungulate
    or "Struthio camelus" -> camelid), falling back to keyword heuristics
    for common nicknames, non-vertebrates, and uncatalogued organisms.

    Returns one of: human, nhp, murine, ungulate, carnivore,
    other_mammal, bird, fish, other_vertebrate.
    Returns None for non-animal or unrecognizable inputs.
    """
    clade = get_species_clade(raw)
    if clade is not None and clade in _CLADE_TO_MHC_SPECIES:
        return _CLADE_TO_MHC_SPECIES[clade]
    fine = normalize_species(raw)
    if fine is None:
        return None
    return FINE_TO_MHC_SPECIES.get(fine)


_COMMON_ENGLISH_ANIMAL_WORDS = frozenset(
    {
        "macaque",
        "monkey",
        "mouse",
        "rat",
        "pig",
        "dog",
        "cat",
        "cow",
        "cattle",
        "horse",
        "sheep",
        "goat",
        "chicken",
        "duck",
        "turkey",
        "quail",
        "bird",
        "fish",
        "shark",
        "ray",
        "bat",
        "whale",
        "dolphin",
        "porpoise",
        "seal",
        "bear",
        "fox",
        "wolf",
        "deer",
        "frog",
        "toad",
        "newt",
        "salamander",
        "lizard",
        "snake",
        "turtle",
        "crocodile",
        "alligator",
        "devil",
        "opossum",
        "wallaby",
        "kangaroo",
        "koala",
        "wombat",
        "platypus",
        "echidna",
        "rabbit",
        "ferret",
        "mink",
        "baboon",
        "chimp",
        "chimpanzee",
        "gorilla",
        "orangutan",
        "gibbon",
        "marmoset",
        "tamarin",
        "ostrich",
    }
)


def get_latin_name(raw: Optional[str]) -> str:
    """Return the canonical Latin name for a species, or the raw string if unknown."""
    # Preserve an explicit scientific name before applying broad category
    # matching. Otherwise, for example, Macaca fascicularis would collapse to
    # the category default Macaca mulatta. Avoid treating capitalized English
    # common names like "Rhesus macaque" or "House mouse" as Latin binomials.
    if raw:
        explicit = str(raw).split("(", 1)[0].strip()
        if re.match(r"^[A-Z][A-Za-z-]+\s+[a-z][A-Za-z.-]+(?:\s|$)", explicit):
            words = [w.strip(".,").lower() for w in explicit.split()]
            if not any(w in _COMMON_ENGLISH_ANIMAL_WORDS for w in words):
                return explicit
    fine = normalize_species(raw)
    if fine and fine in LATIN_NAMES:
        return LATIN_NAMES[fine]
    # If the raw string looks like a Latin name already (two capitalized words), keep it
    if raw and " " in str(raw).strip():
        return str(raw).strip()
    return str(raw or "")


def extract_latin_binomial(organism: Optional[str]) -> str:
    """Extract the latin binomial from a UniProt organism string.

    Handles formats like:
      "Crocodylus porosus (Saltwater crocodile) (Estuarine crocodile)"
      "Homo sapiens (Human)"
      "Mus musculus"

    Returns the genus + species epithet (e.g. "Crocodylus porosus"),
    or the original string stripped if no parenthetical is found.
    """
    if not organism:
        return ""
    # Strip everything from first '(' onward, then clean up
    binomial = str(organism).split("(")[0].strip()
    # Take only genus + species (first two words) to drop subspecies
    parts = binomial.split()
    if len(parts) >= 2:
        return f"{parts[0]} {parts[1]}"
    return binomial


def full_species_name_alias(raw: Optional[str]) -> str:
    """Return a self-describing concatenated scientific-name alias.

    Binomials use both words (``Homo sapiens`` -> ``HomoSapiens``). Generic
    taxon labels retain ``Sp`` (``Coregonus sp.`` -> ``CoregonusSp``), and a
    genus-only label is preserved rather than shortened. This function never
    invents a 2+2, 4+4, or 5+5 code.
    """
    latin = extract_latin_binomial(get_latin_name(raw))
    if not latin:
        return ""
    words = re.findall(r"[A-Za-z]+", latin)
    if not words:
        return ""
    return "".join(word[:1].upper() + word[1:] for word in words[:2])


def get_canonical_prefix(raw: Optional[str]) -> str:
    """Return the canonical MHC species prefix when source-attested, else full binomial alias.

    Uses ``mhcgnomes`` source-attested MHC prefixes (e.g. ``HLA``, ``H2``,
    ``Gaga``, ``Mamu``, ``Saha``, ``FLA``, ``BoLA``, ``DLA``, ``SLA``) and
    falls back to the self-describing full binomial alias (e.g.
    ``CyanistesCaeruleus``) so mechanically generated short codes are never
    emitted as canonical identifiers.
    """
    from .alleles import canonical_species_prefix

    latin = get_latin_name(raw)
    sp = _lookup_mhcgnomes_species(latin or raw)
    if sp is not None:
        prefix = canonical_species_prefix(sp)
        if prefix:
            return prefix
    return full_species_name_alias(raw)
