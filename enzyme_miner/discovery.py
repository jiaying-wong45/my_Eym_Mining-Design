"""Find and describe evidence for ordinary industrial reaction analogues."""

import hashlib
from urllib.parse import urlencode

from .reactions import ALIASES, BOTH, ReactionCatalogUnavailable, equation_parts, reaction_search_terms, verified_catalog

# Each row describes one carbon skeleton of common fermentation or flavor compounds.
# A pair must preserve that skeleton to qualify. Rhea supplies the actual reference reactions.
STRAIGHT_CHAIN = (
    ("ethanol", "acetaldehyde", "acetate"),
    ("propan-1-ol", "propanal", "propanoate"),
    ("butan-1-ol", "butanal", "butanoate"),
    ("pentan-1-ol", "pentanal", "pentanoate"),
    ("hexan-1-ol", "hexanal", "hexanoate"),
    ("heptan-1-ol", "heptanal", "heptanoate"),
    ("octan-1-ol", "octanal", "octanoate"),
)
COFACTORS = {"h(+)", "h2o", "nad(+)", "nadh", "nadp(+)", "nadph", "o2", "h2o2"}
PAIRS = ((0, 1, "伯醇氧化为醛"), (1, 0, "醛还原为伯醇"), (1, 2, "醛氧化为羧酸"))
DISCOVERY_LABELS = {
    "chemical": "已报道的自发反应，无需挖酶",
    "rhea": "Rhea 反应记录",
    "rhea_literature": "Rhea 反应记录与实验论文",
    "kegg": "KEGG 反应记录",
    "literature_reference": "实验论文与参考酶家族",
    "provided_reference": "用户示例酶的家族注释",
    "reaction_analogy": "相似反应推断",
    "curated": "已有案例与公开数据库",
    "unresolved": "暂未找到可用的检索依据",
}


def target_transformation(equation):
    try:
        lhs, arrow, rhs = equation_parts(equation)
    except ValueError:
        return None
    if arrow in BOTH or arrow == "=":
        return None
    left, right = [[(count, term) for count, term in side if term not in COFACTORS] for side in (lhs, rhs)]
    for reactant, product, label in PAIRS:
        for skeleton in STRAIGHT_CHAIN:
            if (left, right) == ([(1, skeleton[reactant])], [(1, skeleton[product])]):
                auxiliary = ({term for _, term in lhs if term in COFACTORS},
                             {term for _, term in rhs if term in COFACTORS})
                return skeleton, reactant, product, label, auxiliary
    return None


def related_reactions(target):
    skeleton, reactant, product, label, auxiliary = target
    try:
        catalog = verified_catalog()
    except ReactionCatalogUnavailable:
        return []
    evidence = []
    for identifier, (equation, _, lhs, rhs) in catalog.items():
        for left, right in ((lhs, rhs), (rhs, lhs)):
            left_aux, right_aux = ({term for _, names in side for term in COFACTORS & names}
                                   for side in (left, right))
            if auxiliary[0] - left_aux or auxiliary[1] - right_aux:
                continue
            ordinary = [[(count, names) for count, names in side if not COFACTORS & names] for side in (left, right)]
            if any(len(side) != 1 or side[0][0] != 1 for side in ordinary):
                continue
            substrate, result = (side[0][1] for side in ordinary)
            for other in STRAIGHT_CHAIN:
                if other == skeleton or other[reactant] not in substrate or other[product] not in result:
                    continue
                evidence.append({"rhea": identifier, "equation": equation, "substrate": other[reactant],
                                 "product": other[product], "transformation": label,
                                 "distance": abs(STRAIGHT_CHAIN.index(skeleton) - STRAIGHT_CHAIN.index(other))})
    unique = {(row["rhea"], row["substrate"], row["product"]): row for row in evidence}
    return sorted(unique.values(), key=lambda row: (row["distance"], row["rhea"]))


def publication_leads(equation, sync, *, input_equation=None):
    from .residues import EPMC, literature_snapshot

    phrases = []
    normalized = reaction_search_terms(equation)
    original = reaction_search_terms(input_equation) if input_equation else normalized
    for name, input_name in zip(normalized, original, strict=True):
        # A registry ID is useful for Rhea, while article text may use only the name.
        names = {name, input_name}
        terms = sorted(names | {alias for alias, canonical in ALIASES.items()
                                if canonical in names and alias.isascii()})
        terms = [value.replace('"', " ") for value in terms]
        phrases.append("(" + " OR ".join(f'TITLE_ABS:"{value}"' for value in terms) + ")")
    query = " AND ".join([*phrases, '(TITLE_ABS:enzyme OR TITLE_ABS:enzymatic OR TITLE_ABS:hydroxylase '
                                    'OR TITLE_ABS:dehydrogenase OR TITLE_ABS:oxidase OR TITLE_ABS:biocatalysis)'])
    fingerprint = hashlib.sha256(query.encode()).hexdigest()[:20]
    url = EPMC + "search?" + urlencode({"query": query, "format": "json", "pageSize": 8})
    return literature_snapshot(f"reaction_literature_{fingerprint}.json", [url], sync)


def expand_analogy(step, sync):
    if not step.get("seed_recoverable") or not step.get("resolution_error"):
        return
    target = target_transformation(step["equation"])
    if target is None:
        return
    if "reaction_publications" not in step:
        step["reaction_publications"] = publication_leads(
            step["equation"], sync, input_equation=step.get("input_equation"),
        )
    related = related_reactions(target)
    if not related:
        return
    step["related_rhea"] = [row["rhea"] for row in related]
    signature = (*target[:3], *(sorted(side) for side in target[4]), step["related_rhea"])
    fingerprint = hashlib.sha256(repr(signature).encode()).hexdigest()[:12]
    step.update(discovery_method="reaction_analogy", analogy_evidence=related,
                source_case=f"seed_analogy_{fingerprint}", source_step="reaction")
    step["reaction_lookup_note"] = step.pop("resolution_error")
