"""Diploid genotype of the colorectal driver panel and its effect on gene function.

`alleles[i, g, a]` is True when allele `a` of gene `g` in cell `i` is mutated.
Tumour suppressors lose function only when both alleles are hit (two-hit model);
the KRAS oncogene is activated by a single hit (dominant).
"""
from __future__ import annotations

import numpy as np

from .intracellular import Modifiers

GENES = ("APC", "KRAS", "TP53", "SMAD4", "MLH1", "RB1", "B2M", "CD274")
GENE_INDEX = {g: i for i, g in enumerate(GENES)}
ONCOGENES = frozenset({"KRAS", "CD274"})     # CD274 = PD-L1; a gain (e.g. amplification)
# genes whose disruption transforms a cell (not the caretaker MLH1 or the immune genes)
ONCOGENIC_DRIVERS = ("APC", "KRAS", "TP53", "SMAD4", "RB1")
N_GENES = len(GENES)


def wild_type(n: int) -> np.ndarray:
    return np.zeros((n, N_GENES, 2), dtype=bool)


def tsg_function(alleles: np.ndarray, gene: str) -> np.ndarray:
    return (~alleles[:, GENE_INDEX[gene]].all(axis=1)).astype(float)


def oncogene_active(alleles: np.ndarray, gene: str) -> np.ndarray:
    return alleles[:, GENE_INDEX[gene]].any(axis=1).astype(float)


def modifiers(alleles: np.ndarray) -> Modifiers:
    return Modifiers(
        apc=tsg_function(alleles, "APC"),
        kras_active=oncogene_active(alleles, "KRAS"),
        tp53=tsg_function(alleles, "TP53"),
        smad4=tsg_function(alleles, "SMAD4"),
        rb1=tsg_function(alleles, "RB1"),
    )


def driver_hits(alleles: np.ndarray) -> np.ndarray:
    """Number of functionally disrupted genes per cell."""
    hits = np.zeros(len(alleles), dtype=int)
    for g in GENES:
        hits += (oncogene_active(alleles, g) if g in ONCOGENES
                 else 1 - tsg_function(alleles, g)).astype(int)
    return hits


# ---------------------------------------------------------------- mutation
SCENARIO_GERMLINE = {"sporadic": (), "fap": ("APC",), "lynch": ("MLH1",)}


def germline(n: int, scenario: str) -> np.ndarray:
    """Starting genotype: every cell carries one inherited hit for FAP / Lynch."""
    if scenario not in SCENARIO_GERMLINE:
        raise ValueError(f"unknown scenario '{scenario}'; use {sorted(SCENARIO_GERMLINE)}")
    alleles = wild_type(n)
    for gene in SCENARIO_GERMLINE[scenario]:
        alleles[:, GENE_INDEX[gene], 0] = True
    return alleles


def mutate(alleles: np.ndarray, damage: float, p, rng: np.random.Generator) -> list[tuple[str, int]]:
    """Mutations acquired by one newborn cell (in place on its (N_GENES, 2) alleles).

    Each intact allele is hit with probability μ_eff (point mutation, raised by MMR loss
    and residual DNA damage). The last intact allele of a tumour suppressor can also be
    lost by LOH at loh_factor·μ. KRAS needs one specific activating hit.
    """
    mmr = p.mmr_factor if alleles[GENE_INDEX["MLH1"]].all() else 1.0
    mu_point = p.mu * mmr * (1.0 + p.damage_factor * damage)
    events = []
    for gene, rate in p.gene_rates.items():
        if rate <= 0:
            continue
        g = GENE_INDEX[gene]
        if gene in ONCOGENES:
            if not alleles[g].any() and rng.random() < mu_point * rate * p.oncogene_factor:
                alleles[g, 0] = True
                events.append((gene, 0))
            continue
        intact = np.flatnonzero(~alleles[g])
        if len(intact) == 2:
            for a in intact:
                if rng.random() < mu_point * rate:
                    alleles[g, a] = True
                    events.append((gene, int(a)))
        elif len(intact) == 1:
            if rng.random() < (mu_point + p.loh_factor * p.mu) * rate:
                alleles[g, intact[0]] = True
                events.append((gene, int(intact[0])))
    return events


# ---------------------------------------------------------------- phenotype classes
def dysplastic(alleles: np.ndarray) -> np.ndarray:
    """At least one oncogenic driver disrupted. B2M, CD274 or MLH1 changes on their own leave
    a cell untransformed: no chemokine, no NK stress ligands, not a tumour cell."""
    hit = np.zeros(len(alleles), dtype=bool)
    for gene in ONCOGENIC_DRIVERS:
        hit |= (oncogene_active(alleles, gene) if gene in ONCOGENES
                else 1 - tsg_function(alleles, gene)).astype(bool)
    return hit


def invasive(alleles: np.ndarray) -> np.ndarray:
    """Basement-membrane breach needs both SMAD4 and TP53 lost."""
    return (tsg_function(alleles, "SMAD4") == 0) & (tsg_function(alleles, "TP53") == 0)


def genotype_key(alleles: np.ndarray) -> np.ndarray:
    """Bit g is set when gene g is functionally disrupted (2**N_GENES classes)."""
    key = np.zeros(len(alleles), dtype=np.int64)
    for g, gene in enumerate(GENES):
        hit = oncogene_active(alleles, gene) if gene in ONCOGENES else 1 - tsg_function(alleles, gene)
        key |= hit.astype(np.int64) << g
    return key


def key_label(key: int) -> str:
    genes = [gene for g, gene in enumerate(GENES) if key >> g & 1]
    return "+".join(genes) if genes else "no driver loss"


# ---------------------------------------------------------------- immune phenotype
def mhc_class_i(alleles: np.ndarray) -> np.ndarray:
    """1 while at least one B2M allele is intact; 0 once both are lost (no MHC-I)."""
    return tsg_function(alleles, "B2M")


def pd_l1(alleles: np.ndarray) -> np.ndarray:
    return oncogene_active(alleles, "CD274")


def immunogenicity(tmb: np.ndarray, half: float) -> np.ndarray:
    """Chance that a cell presents a neoantigen T cells recognise, rising with mutation burden."""
    tmb = np.asarray(tmb, dtype=float)
    return tmb / (tmb + half)
