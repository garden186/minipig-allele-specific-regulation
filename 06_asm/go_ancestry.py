"""Porcine GO biological-process annotations and their ancestor terms."""
import gzip
from collections import defaultdict
from pathlib import Path


def need(condition, message):
    if not condition:
        raise ValueError(message)

ROOTS = {"biological_process":"GO:0008150", "molecular_function":"GO:0003674",
         "cellular_component":"GO:0005575"}


def parse_obo(path):
    terms, aliases, header = {}, {}, {}
    current = None
    def finish():
        if current and "id" in current:
            need(current["id"] not in terms, "Duplicate ontology ID")
            terms[current["id"]] = current
    opener = gzip.open if Path(path).suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8") as f:
        for raw in f:
            line = raw.strip()
            if line.startswith("["):
                finish()
                current = dict(parents=[],alt_id=[],replaced_by=[],obsolete=False) if line == "[Term]" else None
                continue
            if ": " not in line:
                continue
            key, value = line.split(": ", 1)
            if current is None:
                if key in ("data-version", "format-version"):
                    header[key] = value
            elif key in ("id", "name", "namespace"):
                current[key] = value
            elif key == "is_obsolete":
                current["obsolete"] = value == "true"
            elif key in ("alt_id", "replaced_by"):
                current[key].append(value.split()[0])
            elif key == "is_a":
                current["parents"].append(value.split()[0])
            elif key == "relationship" and value.startswith("part_of "):
                current["parents"].append(value.split()[1])
    finish()
    for term, data in terms.items():
        for alt in data["alt_id"]:
            need(alt not in aliases and alt not in terms, "Duplicate alternate ontology ID")
            aliases[alt] = term
    return terms, aliases, header


class Graph:
    def __init__(self, terms, aliases):
        self.terms, self.aliases = terms, aliases
        self.cache, self.active = {}, set()

    def resolve(self, term):
        seen, changed = set(), False
        while True:
            need(term not in seen, "GO replacement cycle")
            seen.add(term)
            if term in self.aliases:
                term, changed = self.aliases[term], True
            if term not in self.terms:
                return None, "UNKNOWN_ID"
            data = self.terms[term]
            if data["obsolete"]:
                if len(data["replaced_by"]) != 1:
                    return None, "OBSOLETE_UNRESOLVED"
                term, changed = data["replaced_by"][0], True
                continue
            return term, "RESOLVED_ID" if changed else "ACTIVE"

    def ancestors(self, term):
        if term in self.cache:
            return self.cache[term]
        need(term not in self.active, "GO ancestry cycle")
        self.active.add(term)
        result = {term}
        for raw in self.terms[term]["parents"]:
            p, _ = self.resolve(raw)
            need(p is not None, "Unresolved GO parent: " + raw)
            if self.terms[p]["namespace"] == self.terms[term]["namespace"]:
                result.update(self.ancestors(p))
        self.active.remove(term)
        self.cache[term] = frozenset(result)
        return self.cache[term]


def bp_annotations(obo, gene_terms, genes):
    """Expand direct (gene_id, GO_ID) pairs using is_a and part_of within biological process."""
    terms, aliases, _ = parse_obo(obo)
    graph = Graph(terms, aliases)
    background = set(genes)
    expanded = defaultdict(set)
    for gene, raw in gene_terms:
        if gene not in background or not raw:
            continue
        term, _ = graph.resolve(raw)
        if term is not None and terms[term]["namespace"] == "biological_process":
            expanded[gene].update(graph.ancestors(term) - {ROOTS["biological_process"]})
    return {gene: terms for gene, terms in expanded.items() if terms}
