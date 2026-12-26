"""Match a user-specified reaction against the archived Rhea release."""

import csv
import os
import hashlib
import json
import re
import unicodedata
from functools import lru_cache
from fractions import Fraction
from pathlib import Path

from .sources import RAW, digest

RHEA_ID = re.compile(r"RHEA:\s*(\d+)", re.I)
REACTION_TOKENS = re.compile(r"[()\[\]]|<=>|<->|⇌|↔|=>|->|→|=|<-|←")
REVERSE = {"<-", "←"}
BOTH = {"<=>", "<->", "⇌", "↔"}
BENZOIC_LOCANTS = {"邻": "2", "鄰": "2", "间": "3", "間": "3", "对": "4", "對": "4"}
BENZOIC_POSITION_NAME = re.compile(
    r"(?:([234])\s*-?\s*|([邻鄰间間对對])(?:位)?\s*-?\s*)"
    r"([羟羥]基|氨基|甲基|甲氧基|硝基|氟|氯|溴|碘)苯甲酸"
)
ALIASES = {
    "甘油": "glycerol",
    "甘油酸": "glycerate",
    "d-甘油酸": "(r)-glycerate",
    "d-glycerate": "(r)-glycerate",
    "葡萄糖": "d-glucose",
    "glucose": "d-glucose",
    "纤维二糖": "d-cellobiose",
    "木二糖": "d-xylobiose",
    "木糖": "d-xylose",
    "乙酸乙酯": "ethyl acetate",
    "醋酸乙酯": "ethyl acetate",
    "醋酸": "acetate",
    "l-丙氨酸": "l-alanine",
    "l-谷氨酸": "l-glutamate",
    "α-酮戊二酸": "2-oxoglutarate",
    "2-氧代戊二酸": "2-oxoglutarate",
    "葡萄糖-6-磷酸": "d-glucose 6-phosphate",
    "6-磷酸葡萄糖": "d-glucose 6-phosphate",
    "glucose-6-phosphate": "d-glucose 6-phosphate",
    "glucose 6-phosphate": "d-glucose 6-phosphate",
    "d-glucose-6-phosphate": "d-glucose 6-phosphate",
    "d-阿洛酮糖": "d-allulose",
    "d-psicose": "d-allulose",
    "乙醇": "ethanol",
    "乙醛": "acetaldehyde",
    "丙酮酸": "pyruvate",
    "分支酸": "chebi:17333",
    "chorismic acid": "chebi:17333",
    "2-羟基苯甲酸": "chebi:16914",
    "2-hydroxybenzoic acid": "chebi:16914",
    "3-羟基苯甲酸": "chebi:30764",
    "3-hydroxybenzoic acid": "chebi:30764",
    "4-羟基苯甲酸": "chebi:30763",
    "4-hydroxybenzoic acid": "chebi:30763",
    "p-hydroxybenzoic acid": "chebi:30763",
    "l-乳酸": "(s)-lactate",
    "l-lactate": "(s)-lactate",
    "d-乳酸": "(r)-lactate",
    "d-lactate": "(r)-lactate",
    "water": "h2o",
    "水": "h2o",
    "nad+": "nad(+)",
    "nadp+": "nadp(+)",
    "h+": "h(+)",
    "hydron": "h(+)",
    "l-赖氨酸": "l-lysine",
    "赖氨酸": "l-lysine",
    "2k6ac": "6-amino-2-oxohexanoate",
    "2-酮-6-氨基己酸": "6-amino-2-oxohexanoate",
    "6-氨基-2-氧代己酸": "6-amino-2-oxohexanoate",
    "2-keto-6-aminocaproate": "6-amino-2-oxohexanoate",
    "2-keto-6-aminocaproic acid": "6-amino-2-oxohexanoate",
    "6-amino-2-oxohexanoic acid": "6-amino-2-oxohexanoate",
    "5-氨基戊醛": "5-aminopentanal",
    "5-aminovaleraldehyde": "5-aminopentanal",
    "5-氨基戊酸": "5-aminopentanoate",
    "5-ava": "5-aminopentanoate",
    "5-aminovalerate": "5-aminopentanoate",
    "5-aminovaleric acid": "5-aminopentanoate",
    "5-aminopentanoic acid": "5-aminopentanoate",
    "ethanoic acid": "acetate",
    "acetic acid": "acetate",
    "乙酸": "acetate",
    "乙酰磷酸": "acetyl phosphate",
    "h+": "h(+)",
    "nh4+": "nh4(+)",
    "nad+": "nad(+)",
    "nadp+": "nadp(+)",
    "富马酸": "fumarate",
    "延胡索酸": "fumarate",
    "fumaric acid": "fumarate",
    "l-天冬氨酸": "l-aspartate",
    "l-天门冬氨酸": "l-aspartate",
    "l-aspartic acid": "l-aspartate",
    "丙醛": "propanal",
    "丙酸": "propanoate",
    "propionic acid": "propanoate",
    "戊醛": "pentanal",
    "戊酸": "pentanoate",
    "pentanoic acid": "pentanoate",
    "1-propanol": "propan-1-ol",
    "1-butanol": "butan-1-ol",
    "1-pentanol": "pentan-1-ol",
    "1-hexanol": "hexan-1-ol",
    "1-heptanol": "heptan-1-ol",
    "1-octanol": "octan-1-ol",
    "heptanoic acid": "heptanoate",
    "octanoic acid": "octanoate",
    "δ1-哌啶-2-羧酸": "delta(1)-piperideine-2-carboxylate",
    "δ1-哌啶-2-甲酸": "delta(1)-piperideine-2-carboxylate",
    "1-piperideine-2-carboxylic acid": "delta(1)-piperideine-2-carboxylate",
    "l-哌啶酸": "l-pipecolate",
    "l-哌啶-2-羧酸": "l-pipecolate",
    "l-pipecolic acid": "l-pipecolate",
    "l-pipecolinic acid": "l-pipecolate",
    "cis-3-hydroxypipecolic acid": "cis-3-hydroxy-l-pipecolate",
    "cis-3-hydroxy-l-pipecolic acid": "cis-3-hydroxy-l-pipecolate",
    "cis-3-hydroxy-l-pipecolinic acid": "cis-3-hydroxy-l-pipecolate",
    "(2s,3r)-3-hydroxypipecolic acid": "cis-3-hydroxy-l-pipecolate",
    "(2s,3r)-3-hydroxypipecolate": "cis-3-hydroxy-l-pipecolate",
    "2-oxoglutaric acid": "2-oxoglutarate",
    "alpha-ketoglutarate": "2-oxoglutarate",
    "α-ketoglutarate": "2-oxoglutarate",
    "反式-4-羟基-l-哌啶酸": "trans-4-hydroxy-l-pipecolate",
    "反式-4-羟基-l-哌啶-2-羧酸": "trans-4-hydroxy-l-pipecolate",
    "trans-4-hydroxy-l-pipecolic acid": "trans-4-hydroxy-l-pipecolate",
    "环己醇": "cyclohexanol",
    "环己酮": "cyclohexanone",
    "ε-己内酯": "hexano-6-lactone",
    "己内酯": "hexano-6-lactone",
    "ε-caprolactone": "hexano-6-lactone",
    "epsilon-caprolactone": "hexano-6-lactone",
    "l-α-aminoadipic acid": "l-2-aminoadipate",
    "l-alpha-aminoadipic acid": "l-2-aminoadipate",
    "l-2-aminoadipic acid": "l-2-aminoadipate",
    "δ-(l-α-aminoadipyl)-l-cysteinyl-d-valine": "chebi:58572",
    "delta-(l-alpha-aminoadipyl)-l-cysteinyl-d-valine": "chebi:58572",
    "delta-(l-alpha-aminoadipoyl)-l-cysteinyl-d-valine": "chebi:58572",
}
COMMON_SEARCH_PARTICIPANTS = {
    "h(+)", "h2o", "o2", "dioxygen", "oxygen", "h2o2", "co2", "carbon dioxide",
    "nad(+)", "nadh", "nadp(+)", "nadph", "atp", "adp", "amp", "phosphate", "diphosphate",
    "2-oxoglutarate", "succinate", "chebi:16810", "chebi:15379", "chebi:16526", "chebi:30031",
    "chebi:15377", "chebi:15378", "chebi:58349", "chebi:57783", "chebi:57540", "chebi:57945",
    "chebi:30616", "chebi:456216",
}
CONFIRMATION_ALIASES = {
    "木糖": "d-xylose", "d-木糖": "d-xylose",
    "木酮糖": "d-xylulose", "d-木酮糖": "d-xylulose",
    "果糖": "d-fructose", "d-果糖": "d-fructose", "fructose": "d-fructose",
    "d-葡萄糖": "d-glucose", "xylose": "d-xylose", "xylulose": "d-xylulose",
    "氨": "chebi:28938", "氨气": "chebi:28938", "铵": "chebi:28938", "铵离子": "chebi:28938",
    "ammonia": "chebi:28938", "nh3": "chebi:28938", "chebi:16134": "chebi:28938",
    "谷氨酸": "l-glutamate", "l-谷氨酸": "l-glutamate", "l-glutamic acid": "l-glutamate",
    "谷氨酰胺": "l-glutamine", "l-谷氨酰胺": "l-glutamine",
    "磷酸": "phosphate", "无机磷酸": "phosphate", "磷酸盐": "phosphate", "磷酸根": "phosphate",
    "inorganic phosphate": "phosphate", "orthophosphate": "phosphate",
}
SUGAR_FORMS = {
    "glucose": "glucose", "glucopyranose": "glucose", "glucofuranose": "glucose",
    "fructose": "fructose", "fructopyranose": "fructose", "fructofuranose": "fructose",
    "xylose": "xylose", "xylopyranose": "xylose", "xylofuranose": "xylose",
    "xylulose": "xylulose", "xylulopyranose": "xylulose", "xylulofuranose": "xylulose",
    "galactose": "galactose", "galactopyranose": "galactose", "galactofuranose": "galactose",
    "arabinose": "arabinose", "arabinopyranose": "arabinose", "arabinofuranose": "arabinose",
}
NO_REACTION_CONFIRMATION = (
    "没有匹配到可确认的反应。请核对化合物全称、立体构型，"
    "并补齐辅酶等参与物，也可填写有向 Rhea 编号或完整反应 SMILES。"
)
LITERATURE = json.loads(Path(__file__).with_name("literature_reactions.json").read_text(encoding="utf-8"))
SPONTANEOUS_STEPS = {
    31068: ("2-酮-6-氨基己酸自发环化", "https://doi.org/10.3389/fmicb.2022.842804"),
}


class ReactionNotFound(ValueError):
    pass


class ReactionDetailsRequired(ReactionNotFound):
    def __init__(self, message, steps):
        super().__init__(message)
        self.steps = steps


class ReactionCatalogUnavailable(ReactionNotFound):
    pass


class ReactionAmbiguous(ValueError):
    def __init__(self, message, choices=()):
        super().__init__(message)
        self.choices = choices


class ReactionChainMismatch(ValueError):
    pass


def benzoic_position_names(name):
    """Return equivalent numeric and Chinese locants for a named benzoic acid."""
    if not (match := BENZOIC_POSITION_NAME.fullmatch(name)):
        return ()
    position, orientation, substituent = match.groups()
    position = position or BENZOIC_LOCANTS[orientation]
    positional_prefix = {"2": "邻", "3": "间", "4": "对"}[position]
    parent = substituent.replace("羥", "羟") + "苯甲酸"
    return f"{position}-{parent}", f"{positional_prefix}{parent}"


def normalize(name):
    name = " ".join(unicodedata.normalize("NFKC", name).casefold().split())
    name = re.sub(r"(?<=\w)\s*[-‐‑–—−]\s*(?=\w)", "-", name)
    if variants := benzoic_position_names(name):
        name = variants[0]
    if name not in ALIASES:
        name = re.sub(r"(?<!\w)[αβ](?=[,-])", lambda match: {"α": "alpha", "β": "beta"}[match[0]], name)
    if os.environ.get("ENZYME_MINER_LONGSEQ_RUN") != "G00":
        # Preserve anomer and D/L prefixes when resolving neutral sugar synonyms.
        sugars = {"棉子糖": "raffinose", "棉籽糖": "raffinose", "蔗糖": "sucrose", "乳糖": "lactose",
                  "葡萄糖": "glucose", "半乳糖": "galactose", "果糖": "fructose", "甘露糖": "mannose",
                  "核糖": "ribose", "木糖": "xylose", "阿拉伯糖": "arabinose"}
        if (term := re.fullmatch(r"((?:alpha-|beta-)?(?:d-|l-)?)([一-龥]+)", name)) and term[2] in sugars:
            if term[1] or name not in ALIASES:
                return term[1]+sugars[term[2]]
    if synonyms := re.fullmatch(r"(.+?)\s*\(([^()]+)\)", name):
        base, alias = (value.strip() for value in synonyms.groups())
        if alias in ALIASES and ALIASES.get(base, base) == ALIASES[alias]:
            return ALIASES[alias]
        if name.startswith(base + " ") and re.fullmatch(r"[a-z][a-z0-9]{1,11}", alias):
            parts = re.findall(r"[a-z]+|[0-9]+", base)
            initials = "".join(part if part.isdecimal() else part[0] for part in parts)
            if alias == initials:
                name = base
    return ALIASES.get(name, name)


def components(side):
    terms = []
    for value in re.split(r"\s+\+\s+|\+(?=[^\s()+])", side.strip()):
        match = re.fullmatch(r"(?:(\d+)\s+)?(.+?)", value.strip())
        if not match or match[1] == "0":
            raise ValueError("请填写箭头两侧的化合物，并用带空格的 + 分隔。")
        terms.append((int(match[1] or 1), normalize(match[2])))
    return terms


def split_reaction_arrows(text):
    text = unicodedata.normalize("NFKC", text).strip()
    parts = []
    depth = start = 0
    for token in REACTION_TOKENS.finditer(text):
        value = token[0]
        if value in ("(", "["):
            depth += 1
        elif value in (")", "]"):
            depth = max(0, depth - 1)
        elif depth == 0:
            parts.extend((text[start:token.start()], value))
            start = token.end()
    parts.append(text[start:])
    return parts


def equation_parts(text):
    parts = split_reaction_arrows(text)
    if len(parts) != 3:
        raise ValueError("请输入包含反应箭头的方程式，或输入 Rhea 编号。")
    left, arrow, right = parts
    lhs, rhs = components(left), components(right)
    return (rhs, arrow, lhs) if arrow in REVERSE else (lhs, arrow, rhs)


def separate_equations(text):
    equations = [part.strip() for part in re.split(r"[;；\r\n]+", text) if part.strip()]
    return equations if len(equations) > 1 else []


def chain_equations(text):
    if equations := separate_equations(text):
        for equation in equations:
            equation_parts(equation)
        return equations
    parts = split_reaction_arrows(text)
    if len(parts) < 5:
        return []
    compounds, arrows = parts[::2], parts[1::2]
    if not all(part.strip() for part in compounds):
        raise ValueError("请输入每个中间体，例如 甘油 → 甘油酸 → 丙酮酸。")
    if any(arrow in REVERSE or arrow == "=" for arrow in arrows):
        raise ValueError("请按列出的底物到产物顺序写多步反应，并用 → 或 ⇌ 标记各步。")
    return [
        f"{left.strip()} {arrow} {right.strip()}"
        for left, arrow, right in zip(compounds[:-1], arrows, compounds[1:], strict=True)
    ]


def find_literature(text):
    identifier = RHEA_ID.fullmatch(text.strip())
    if identifier:
        wanted = int(identifier[1])
    else:
        try:
            lhs, arrow, rhs = equation_parts(text)
        except ValueError:
            return None
        if arrow in BOTH or arrow == "=":
            return None
        wanted = (sorted(lhs), sorted(rhs))
    for item in LITERATURE:
        for expression in (item["equation"], *item["aliases"]):
            if alias := RHEA_ID.fullmatch(expression):
                match = int(alias[1])
            else:
                left, _, right = equation_parts(expression)
                match = (sorted(left), sorted(right))
            if match != wanted:
                continue
            step = {key: value for key, value in item.items() if key not in {"key", "aliases"}}
            step.update(id="reaction", role="core", stage=1, ec=[], rhea=[])
            reference = step.pop("rhea_reference", None)
            try:
                _, [exact], _ = find_reaction(f"RHEA:{reference}" if reference else step["equation"])
            except ValueError:
                exact = None  # A missing or ambiguous Rhea record leaves the named literature route available.
            if identifier and (wanted != reference or not exact or reference not in exact["rhea_direction_ids"][:2]):
                return None
            if exact and (reference or exact["rhea_match"] == "equation"):
                if not identifier:
                    complete_left, _, complete_right = equation_parts(exact["equation"])
                    exact["unprovided_participants"] = max(0, len(complete_left) + len(complete_right) - len(lhs) - len(rhs))
                step = {**step, **exact, "label": step["label"], "lookup": step["lookup"]}
            return item["key"], [step], "literature_match"
    return None


@lru_cache(maxsize=2)
def load_catalog(table, checksum):
    if digest(table) != checksum:
        raise ReactionCatalogUnavailable("本地 Rhea 反应快照未通过校验。")
    with table.open(encoding="utf-8-sig", newline="") as handle:
        return parse_catalog(handle)


def parse_catalog(handle):
    reactions = {}
    for row in csv.DictReader(handle, delimiter="\t"):
        identifier = RHEA_ID.fullmatch(row["Reaction identifier"])
        if not identifier:
            continue
        try:
            left, _, right = equation_parts(row["Equation"])
        except ValueError:
            continue
        participants = left + right
        ids = row["ChEBI identifier"].split(";")
        names = row["ChEBI name"].split(";")
        # Rhea lists participants in the order used in the equation.
        if len(participants) == len(ids) == len(names):
            slots = [
                (count, frozenset({term, normalize(chebi_id), normalize(name)}))
                for (count, term), chebi_id, name in zip(participants, ids, names)
            ]
        else:
            slots = [(count, frozenset({term})) for count, term in participants]
        reactions[int(identifier[1])] = (
            row["Equation"], row["EC number"], slots[:len(left)], slots[len(left):],
        )
    return reactions


@lru_cache(maxsize=2)
def direction_groups(path, modified):
    if not modified:
        return {}, {}
    with path.open(encoding="utf-8", newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        groups = {
            int(row["RHEA_ID_MASTER"]): tuple(int(row[key]) for key in ("RHEA_ID_LR", "RHEA_ID_RL", "RHEA_ID_BI"))
            for row in rows
        }
    return groups, {identifier: (master, index) for master, ids in groups.items() for index, identifier in enumerate(ids)}


@lru_cache(maxsize=16)
def reviewed_direction_accessions(path, checksum, identifiers):
    if digest(path) != checksum:
        return None
    matches = {identifier: [] for identifier in identifiers}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["DIRECTION"] != "UN" and (identifier := int(row["RHEA_ID"])) in matches:
                matches[identifier].append(row["ID"])
    return matches


def match_side(query, reference):
    positions = set()
    ratios = []
    for count, term in query:
        possible = [index for index, (_, names) in enumerate(reference) if term in names and index not in positions]
        if len(possible) != 1:
            return None
        index = possible[0]
        positions.add(index)
        ratios.append(Fraction(count, reference[index][0]))
    missing = [names for index, (_, names) in enumerate(reference) if index not in positions]
    return ratios, missing


def lookup_filename(text):
    normalized = " ".join(unicodedata.normalize("NFKC", text).casefold().split())
    return f"rhea-lookup-{hashlib.sha256(normalized.encode('utf-8')).hexdigest()[:20]}.tsv"


def reaction_search_terms(text, *, preserve_names=()):
    left, _, right = equation_parts(text)
    terms = []
    for side in (left, right):
        names = [name if name in preserve_names else CONFIRMATION_ALIASES.get(name, name) for _, name in side]
        preferred = [name for name in names
                     if name not in COMMON_SEARCH_PARTICIPANTS and name not in {"chebi:28938", "nh4(+)"}]
        terms.append(next(iter(preferred or names)))
    return tuple(terms)


def lookup_query(text, *, compound_options=None):
    direct = RHEA_ID.fullmatch(text.strip())
    if direct:
        selected = int(direct[1])
        path = RAW / "rhea-directions.tsv"
        _, by_direction = direction_groups(path, path.stat().st_mtime_ns if path.is_file() else None)
        return f"id:{by_direction.get(selected, (selected, None))[0]}"
    terms = []
    for term in reaction_search_terms(text, preserve_names=compound_options or ()):
        if options := (compound_options or {}).get(term):
            parents = {entry["parent_chebi"] for entry in options.values() if entry["relationship"] == "is_a"}
            parents.update(number for number, entry in options.items() if entry.get("search_descendants"))
            identities = {number for number, entry in options.items() if entry["relationship"] == "exact"}
            fields = [f"chebi:{number}" for number in sorted(parents)]
            fields.extend(f"chebi_exact:{number}" for number in sorted(identities - parents))
            if fields:
                terms.append(fields[0] if len(fields) == 1 else f"({' OR '.join(fields)})")
                continue
        term = term.replace('"', " ")
        chebi = re.fullmatch(r"chebi:(\d+)", term)
        terms.append(f"chebi_exact:{chebi[1]}" if chebi else f'"{term}"')
    return " AND ".join(terms)


def find_reaction(text, *, reference_ids=()):
    try:
        return match_catalog(text, "rhea-reactions.tsv", reference_ids=reference_ids)
    except ReactionNotFound:
        filename = lookup_filename(text)
        if not (RAW / filename).is_file():
            raise
        return match_catalog(text, filename, reference_ids=reference_ids)


def verified_catalog(filename="rhea-reactions.tsv"):
    file = RAW / filename
    metadata = file.with_name(file.name + ".meta.json")
    if not file.is_file() or not metadata.is_file():
        raise ReactionCatalogUnavailable("本地缺少 Rhea 通用反应索引，请开启联网获取。")
    try:
        checksum = json.loads(metadata.read_text(encoding="utf-8"))["sha256"]
    except (OSError, ValueError, KeyError) as error:
        raise ReactionCatalogUnavailable("本地 Rhea 反应快照的来源记录无法读取。") from error
    return load_catalog(file, checksum)


@lru_cache(maxsize=8192)
def sugar_parent(name):
    match = re.fullmatch(r"(?:alpha-|beta-|keto-)?([dl])-([a-z]+)", name)
    if match and (parent := SUGAR_FORMS.get(match[2])):
        return f"{match[1]}-{parent}"
    return name


def suggest_reactions(text, *, catalog=None, source="rhea-reactions.tsv", direction_lookup=None,
                      compound_options=None, unresolved_name=None):
    """Find catalogued alternatives for a single equation without assuming a chemical form."""
    try:
        lhs, arrow, rhs = equation_parts(text)
    except ValueError:
        return []
    if separate_equations(text):
        return []
    if unresolved_name and (arrow == "=" or sum(name == unresolved_name for _, name in lhs + rhs) != 1):
        return []
    if not unresolved_name:
        lhs, rhs = [[(count, name if name in (compound_options or {}) else CONFIRMATION_ALIASES.get(name, name))
                     for count, name in side] for side in (lhs, rhs)]
    if any(all(name in COMMON_SEARCH_PARTICIPANTS for _, name in side) for side in (lhs, rhs)):
        return []
    try:
        return match_catalog(text, source, suggestion_query=(lhs, arrow, rhs), catalog=catalog,
                             direction_lookup=direction_lookup, compound_options=compound_options,
                             unresolved_name=unresolved_name)
    except ReactionCatalogUnavailable:
        return []


def ontology_side_matches(query, slots, compound_options, *, unresolved_name=None):
    """Find one-to-one participant assignments with a common stoichiometric scale."""
    edges = []
    for count, name in query:
        compatible = []
        options = compound_options.get(name, {})
        for index, (coefficient, names) in enumerate(slots):
            if name in names:
                compatible.append((index, Fraction(count, coefficient), None))
            elif name == unresolved_name:
                identifiers = {int(token[6:]) for token in names if re.fullmatch(r"chebi:\d+", token)}
                if len(identifiers) == 1:
                    compatible.append((index, Fraction(count, coefficient), {
                        "input": name, "chebi": next(iter(identifiers)), "relationship": "reaction_context",
                    }))
            elif options:
                identifiers = {int(token[6:]) for token in names if re.fullmatch(r"chebi:\d+", token)}
                if matches := identifiers & options.keys():
                    number = min(matches, key=lambda item: (options[item]["relationship"] != "exact", item))
                    compatible.append((index, Fraction(count, coefficient), {"input": name, "chebi": number, **options[number]}))
        if not compatible:
            return
        edges.append(compatible)

    def assign(depth, used, ratio, evidence):
        if depth == len(edges):
            yield ratio, [names for index, (_, names) in enumerate(slots) if index not in used], evidence
            return
        for index, scale, item in edges[depth]:
            if index not in used and (ratio is None or scale == ratio):
                yield from assign(depth + 1, used | {index}, scale, evidence + ([item] if item else []))

    yield from assign(0, set(), None, [])


def suggestion_match(lhs, rhs, left, right, compound_options, unresolved_name=None):
    if unresolved_name:
        if (len(lhs), len(rhs)) != (len(left), len(right)):
            return None
        for ratio, _, lhs_evidence in ontology_side_matches(lhs, left, {}, unresolved_name=unresolved_name):
            for other_ratio, _, rhs_evidence in ontology_side_matches(rhs, right, {}, unresolved_name=unresolved_name):
                if ratio == other_ratio and (evidence := lhs_evidence + rhs_evidence):
                    return [], evidence, False
        return None
    if compound_options:
        for ratio, left_missing, left_evidence in ontology_side_matches(lhs, left, compound_options):
            if any(not names & COMMON_SEARCH_PARTICIPANTS for names in left_missing):
                continue
            for other_ratio, right_missing, right_evidence in ontology_side_matches(rhs, right, compound_options):
                if ratio == other_ratio and (left_evidence or right_evidence) and all(
                    names & COMMON_SEARCH_PARTICIPANTS for names in right_missing
                ):
                    return left_missing + right_missing, left_evidence + right_evidence, False
        return None
    a = match_side(lhs, [(count, names | {sugar_parent(name) for name in names}) for count, names in left])
    if a is None:
        return None
    b = match_side(rhs, [(count, names | {sugar_parent(name) for name in names}) for count, names in right])
    if b is None or len(set(a[0] + b[0])) != 1:
        return None
    missing = a[1] + b[1]
    if any(not names & COMMON_SEARCH_PARTICIPANTS for names in missing):
        return None
    uses_name_hint = match_side(lhs, left) is None or match_side(rhs, right) is None
    return missing, [], uses_name_hint


def match_catalog(text, filename, *, reference_ids=(), suggestion_query=None, catalog=None, direction_lookup=None,
                  compound_options=None, unresolved_name=None):
    if catalog is None:
        catalog = verified_catalog(filename)
    path = RAW / "rhea-directions.tsv"
    groups, by_direction = direction_groups(path, path.stat().st_mtime_ns if path.is_file() else None)
    online = {}

    def group_for(number):
        if number not in groups and direction_lookup and number not in online:
            online[number] = direction_lookup(number)
        record = online.get(number) or {}
        return groups.get(number) or record.get("directions")

    def describe(master, selected, direction, missing, match):
        equation, ec, left_slots, right_slots = catalog[master]
        group = groups.get(master) or (online.get(master) or {}).get("directions")
        remote = online.get(master) or {}
        participants = []
        for side in ((right_slots, left_slots) if direction == 1 else (left_slots, right_slots)):
            entries = []
            for count, names in side:
                chebi = {int(identifier[1]) for name in names if (identifier := re.fullmatch(r"chebi:(\d+)", name))}
                entries.append({"count": count, "chebi": next(iter(chebi)) if len(chebi) == 1 else None})
            participants.append(entries)
        if direction is not None:
            left, right = equation.split(" = ", 1)
            if direction == 1:
                left, right = right, left
            arrow = "<=>" if direction == 2 else "=>"
            equation = f"{left} {arrow} {right}"
        for side, terms in zip(participants, equation_parts(equation)[::2], strict=True):
            for item, (_, name) in zip(side, terms, strict=True):
                item["name"] = name
        omitted = []
        if missing:
            left, _, right = split_reaction_arrows(equation)
            for side in (left, right):
                for participant in side.split(" + "):
                    name = re.sub(r"^\d+\s+", "", participant.strip())
                    if any(normalize(name) in names for names in missing) and name not in omitted:
                        omitted.append(name)
        return {
            "id": "reaction", "label": f"RHEA:{selected}", "equation": equation,
            "ec": sorted(set(re.findall(r"EC:([0-9.-]+)", ec)) | set(remote.get("ec", []))),
            "rhea": [master], "lookup": [],
            "rhea_direction_id": selected, "rhea_direction_ids": list(group) if group else [],
            "rhea_participants": participants, "rhea_transport": remote.get("transport", False),
            "rhea_direction_source": remote.get("source"),
            "role": "chemical" if selected in SPONTANEOUS_STEPS else "core", "stage": 1, "rhea_match": match,
            "rhea_url": f"https://www.rhea-db.org/rhea/{selected}",
            "rhea_snapshot": filename, "unprovided_participants": len(missing),
            "unprovided_participant_labels": omitted,
            "required_rhea_directions": sorted({selected, group[2]}) if direction is not None and group else None,
            "opposite_rhea_id": group[1 - direction] if direction in (0, 1) and group else None,
        }

    if suggestion_query is not None:
        lhs, arrow, rhs = suggestion_query
        choices = []
        for master, (equation, _, left, right) in catalog.items():
            for direction, source_left, source_right in ((0, left, right), (1, right, left)):
                found = suggestion_match(lhs, rhs, source_left, source_right, compound_options, unresolved_name)
                if found is None or not (group := group_for(master)):
                    continue
                missing, evidence, uses_name_hint = found
                selected_direction = 2 if arrow in BOTH else direction
                directions = (direction, 1 - direction) if compound_options and arrow == "=" else (selected_direction,)
                for selected_direction in directions:
                    selected = group[selected_direction]
                    reversed_match = direction if selected_direction == 2 else selected_direction
                    choice = {"rhea_id": selected, "catalog_equation": equation, "reverse_lookup": reversed_match == 1,
                              "requires_confirmation": True,
                              "record": describe(master, selected, selected_direction, missing, "suggestion")}
                    if evidence:
                        choice["compound_matches"] = evidence
                    if uses_name_hint:
                        choice["uses_sugar_form_hint"] = True
                    choices.append(choice)
        return sorted({option["rhea_id"]: option for option in choices}.values(),
                      key=lambda option: (option["record"]["unprovided_participants"], option["rhea_id"]))

    direct = RHEA_ID.fullmatch(text.strip())
    if direct:
        selected = int(direct[1])
        master, direction = by_direction.get(selected, (selected, None))
        if master not in catalog and direction_lookup and (remote := direction_lookup(selected)):
            master = remote["master"]
            online[master] = remote
            direction = remote["directions"].index(selected) if selected in remote["directions"] else None
        if master not in catalog:
            raise ReactionNotFound(f"当前 Rhea 快照未收录 RHEA:{selected}。")
        missing = []
        match = "identifier"
    else:
        lhs, arrow, rhs = equation_parts(text)
        hits = []
        for number, (equation, _, left, right) in catalog.items():
            for reverse, reference_left, reference_right in ((False, left, right), (True, right, left)):
                a = match_side(lhs, reference_left)
                if a is None:
                    continue
                b = match_side(rhs, reference_right)
                if b is None or len(set(a[0] + b[0])) != 1:
                    continue
                missing = a[1] + b[1]
                # A proton is frequently omitted when writing a biological equation.
                partial = any("h(+)" not in names for names in missing)
                hits.append((partial, number, reverse, equation, missing))
                break
        if not hits:
            raise ReactionNotFound("Rhea 快照未匹配到该反应。请核对底物、产物及立体构型，也可使用 ChEBI 编号。")
        best = min(hit[0] for hit in hits)
        options = [hit for hit in hits if hit[0] == best]
        disambiguated = False
        if len(options) > 1 and reference_ids:
            reference_masters = {by_direction.get(number, (number, None))[0] for number in reference_ids}
            consistent = [option for option in options if option[1] in reference_masters]
            if len(consistent) == 1:
                options = consistent
                disambiguated = True
        if len(options) != 1:
            alternatives = "；".join(f"RHEA:{hit[1]}（{hit[3]}）" for hit in options[:5])
            choices = []
            for partial, number, reverse, equation, missing in options:
                direction = (2 if arrow in BOTH else int(reverse)) if arrow != "=" else None
                group = group_for(number) if direction is not None else None
                selected = group[direction] if group else number
                direction = direction if group else None
                choices.append({
                    "rhea_id": selected, "catalog_equation": equation, "reverse_lookup": direction == 1,
                    "record": describe(number, selected, direction, missing, "partial_equation" if partial else "equation"),
                })
            raise ReactionAmbiguous(
                f"找到 {len(options)} 条可能的反应。请选择符合实际反应的记录。{alternatives}", choices
            )
        partial, master, reverse, _, missing = options[0]
        direction = (2 if arrow in BOTH else int(reverse)) if arrow != "=" else None
        group = group_for(master) if direction is not None else None
        selected = group[direction] if group else master
        direction = direction if group else None
        match = "partial_equation" if partial else "equation"
    rhea = describe(master, selected, direction, missing, match)
    if not direct and disambiguated:
        rhea["reference_resolved_ambiguity"] = True
    if selected in SPONTANEOUS_STEPS:
        rhea["label"], rhea["chemical_source"] = SPONTANEOUS_STEPS[selected]
        rhea["role"] = "chemical"
    return f"rhea_{selected}", [rhea], "rhea_match"
