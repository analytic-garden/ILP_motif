#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
motif_ILP.py - ILP method for finding DNA motifs
author: Bill Thompson
license: GPL 3
copyright: 2026-11-18
"""
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
import random
import itertools
import numpy as np
import pulp as pl
import os
import sys
import time
import argparse

def GetArgs() -> argparse.Namespace:
    """Get command line arguments

    Returns
    -------
    argparse.Namespace
        The command line arguments
    """
    def ParseArgs(parser):
        class Parser(argparse.ArgumentParser):
            def error(self, message):
                sys.stderr.write('error: %s\n' % message)
                self.print_help()
                sys.exit(2)

        parser = Parser(description='ILP Motif finder.')
        parser.add_argument("-N", "--num_sequences",
                            help = "Number of sequences to generate. (default = 6)",
                            type = int,
                            required = False,
                            default = 6)
        parser.add_argument("-L", "--seq_length",
                            help = "Length of each sequence. (default = 60)",
                            type = int,
                            required = False,
                            default = 60)
        parser.add_argument("-M", "--motif_base",
                            help = "Motif base. (default = ATTACGAGGG)",
                            type = str,
                            required = False,
                            default = "ATTACGAGGG")
        parser.add_argument("-r", "--random_seed",
                            help = "Random number seed. (default = None)",
                            type = int,
                            required = False,
                            default = None)
        parser.add_argument("-S", "--substitution", 
                            help = "Substitution rates num substitutions rate. -S 0 0.3 -S 1 0.5 -S 2 0.2",
                            nargs="+", 
                            action="append",
                            required = False)
                            
        return parser.parse_args()

    parser = argparse.ArgumentParser()
    args = ParseArgs(parser)
    
    return args

def hamming_distance(s1: str, s2: str) -> int:
    """Calculate the Hamming distance between two strings

    Parameters
    ----------
    s1 : str
        String 1
    s2 : str
        String 2

    Returns
    -------
    int
        The number of differences between the two strings.

    Raises
    ------
    ValueError
        Hamming distance requires the strings to be of equal length.
    """    
    if len(s1) != len(s2):
        raise ValueError("Strings must be of equal length")
    return sum(c1 != c2 for c1, c2 in zip(s1, s2))

def generate_random_sequences(length: int, num_seqs: int) -> list[SeqRecord]:
    """Create a collection of DNA sequences generated at random

    Parameters
    ----------
    length : int
        The length of each sequence.
    num_seqs : int
        How many sequences to generate.

    Returns
    -------
    list[SeqRecord]
        A list of the sequences stored as BioPython SeqRecords.
    """    
    seq_list = []
    for i in range(num_seqs):
        rec = SeqRecord(seq = Seq(''.join(random.choices("ATCG", k = length))), 
                        id = f"seq{i+1}")
        seq_list.append(rec)
    return seq_list

def generate_random_motifs(base: str, num_motifs: int, substitution_rates: tuple[tuple[int, float], ...]) -> list[str]:
    """Generate some random motif sequences,

    Parameters
    ----------
    base : str
        The starting string. Generated strings are variants of thsi string.
    num_motifs : int
        The number of strings to generate.
    substitution_rates : tuple[tuple[int, float], ...]
        Substritution probabilities, each tuple consists of how many substritutions to make and the probability of making those substitutions.

    Returns
    -------
    list[str]
        The generate motif strings.
    """    
    motif_list = []
    
    s = sum([p[1] for p in substitution_rates]) # for normalization   
    for i in range(num_motifs):
        motif = base
        substitutions = np.random.choice([p[0] for p in substitution_rates], 
                                         1, 
                                         p = [p[1]/s for p in substitution_rates])[0]
        for _ in range(substitutions):
            pos = random.randrange(len(base))
            temp = list(motif)
            r = random.choice("ACGT")
            while r == temp[pos]:   # make sure we're not putting the same letter back.
                r = random.choice("ACGT")            
            temp[pos] = r
            motif = "".join(temp)
        motif_list.append(motif)
        
    return motif_list

def insert_motif_in_seq(seq: SeqRecord, motif: str) -> tuple[int, SeqRecord]:
    """Place a motif site in a sequence at a random position.

    Parameters
    ----------
    seq : SeqRecord
        The current sequence.
    motif : str
        The string to insert.

    Returns
    -------
    tuple[int, SeqRecord]
        The position where the site was inserted and the new sequence.

    Raises
    ------
    ValueError
        An empty sequence was found.
    """    
    if seq.seq is None:
        raise ValueError(f"SeqRecord {seq.id!r} has no sequence")
    s = list(seq.seq)
    pos = random.randrange(len(s) - len(motif))
    s[pos:pos+len(motif)] = list(motif)
    seq.seq = Seq("".join(s))
    seq.description = str(pos)
    
    return (pos, seq)

def generate_all_sites(seqs: list[SeqRecord], motif_len: int = 10) -> dict[int, list[str]]:
    """Make a collection of all possible site poistions for later Hamming distance calculations.

    Parameters
    ----------
    seqs : list[SeqRecord]
        A list of sequences.
    motif_len : int, optional
        The length of the sites, by default 10

    Returns
    -------
    dict[int, list[str]]
        A dictionary: the sequence number and a list of possible substrings.
    """    
    W = dict()
    for i, s in enumerate(seqs):
        motif_list = [str(s.seq)[j:j+motif_len] for j in range(len(s) - motif_len + 1)]
        W[i] = motif_list
    
    return W

def ILP(W: dict[int, list[str]]) -> tuple[pl.core.lp_problem.LpProblem, 
                                          dict[tuple[int, int], pl.core.lp_variable.LpVariable], 
                                          dict[tuple[int, int, int, int], pl.core.lp_variable.LpVariable]]:
    """Solve the ILP

    Parameters
    ----------
    W : dict[int, list[str]]
        A dictionary: the sequence number and a list of possible substrings.

    Returns
    -------
    tuple[pl.core.lp_problem.LpProblem, dict[tuple[int, int], pl.core.lp_variable.LpVariable], dict[tuple[int, int, int, int], pl.core.lp_variable.LpVariable]]
        The PuLP LP problem object, optimal x and y values.
    """    
    prob = pl.LpProblem("motif", pl.LpMinimize)

    # define variables
    x = {(i, j): prob.add_variable(f"x_{i}_{j}", cat="Binary") for i in W for j in range(len(W[i]))}
    y = {(i, j, k, l): prob.add_variable(f"y_{i}_{j}_{k}_{l}", cat="Binary")        # continuous suffices
            for i, k in itertools.combinations(W, 2)
            for j in range(len(W[i])) for l in range(len(W[k]))}
    
    # objective 
    prob += pl.lpSum(hamming_distance(W[i][j], W[k][l]) * v for (i, j, k, l), v in y.items())
    
    # constraints
    for i in W:
        prob += pl.lpSum(x[i, j] for j in range(len(W[i]))) == 1       # one window per sequence
    for i, k in itertools.combinations(W, 2):
        for j in range(len(W[i])):
            prob += pl.lpSum(y[i, j, k, l] for l in range(len(W[k]))) == x[i, j]
        for l in range(len(W[k])):
            prob += pl.lpSum(y[i, j, k, l] for j in range(len(W[i]))) == x[k, l]

    prob.solve(pl.COIN_CMD(msg=False))   # use default solver
    
    return prob, x, y    

def main():
    os.environ["PYDEVD_WARN_SLOW_RESOLVE_TIMEOUT"] = "1"   # to avoid an annoying warning message about startup times.
    
    args = GetArgs()
     
    num_seqs = args.num_sequences
    seq_len = args.seq_length
    motif_base = args.motif_base
    substitution_rates = tuple((int(sub[0]), float(sub[1])) for sub in args.substitution)
    
    seed = args.random_seed
    if seed is None:
        seed = int(time.time())
    rng = np.random.default_rng(seed)

    # generate sequences and motif sites
    seqs = generate_random_sequences(seq_len, num_seqs)
    motifs = generate_random_motifs(motif_base, num_seqs, substitution_rates)
      
    # plant the sites
    pos = [0] * num_seqs
    for i in range(num_seqs):
        pos[i], seqs[i] = insert_motif_in_seq(seqs[i], motifs[i])
    
    # solve the ILP   
    W = generate_all_sites(seqs, len(motif_base))
    prob, x, y = ILP(W)
    
    print("Objective:", prob.objective.value())
    print(f"{'Seq': <5} {'pos': <5} {'motif': <15} {'site': <15} {'predicted': <5}")
    for i in W:
        j = next(j for j in range(len(W[i])) if x[i, j].value() > 0.5)
        print(f"{i: <5} {j: <5} {motifs[i]: <15} {W[i][j]: <15} {pos[i]: <5}")
    
if __name__ == "__main__":
    main()
