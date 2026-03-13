# Copyright (C) 2026 Sofia Lima. All rights reserved.
"""
Created on Wed Mar 30 22:45:57 2022

@author: sofia
"""
import argparse
import time
import os
from aminoAcids import HP
import math
import random
from itertools import permutations, product

RANDOM_SEED = 42

CURRTIME = time.strftime('%Y%m%d%H%M%S')
FORCE = True

NUMRUNS = 100       # number of simulations
M = 20              # stagnation limit
COOLRATE = 1000     # cooling rate factor for SA  (smaller value leads to faster cooling/lower acceptance probability)
UNITVECTORS = [(1,0,0), (-1,0,0), (0,1,0), (0,-1,0), (0,0,1), (0,0,-1)]

PENALTY = -2

OUT_PATH = f'output_N{NUMRUNS}M{M}R{COOLRATE}P{abs(PENALTY)}_{CURRTIME}'
OUT_SUBDIR_ENERGY = 'energies'
OUT_SUBDIR_STRUCTURE = 'structures'
OUT_SUBSUBDIR_STEP = 'steps'

class Protein:
	def __init__(self, sequence, coordinates):
		self.seq = sequence
		self.coords = coordinates

def get_hpseq():
	
	if os.path.exists('HPseq.txt') and not FORCE:
		with open('HPseq.txt', 'r') as f:
			fin = f.read()
			protein_name, hp_seq = fin.strip().split('\n')
	else:
		with open('seq.txt') as f:
			#read txt file line by line
			fin = f.read()
			protein_fullname, seq = fin.strip().split('\n')
		hp_seq = HP(seq)
		with open('HPseq.txt', 'w') as f:
			f.write(f'{protein_fullname}\n{"".join(hp_seq)}')
	return hp_seq

def setup_dirs():
	structure_dir = os.path.join(OUT_PATH, OUT_SUBDIR_STRUCTURE)
	step_dir = os.path.join(OUT_PATH, OUT_SUBDIR_ENERGY, OUT_SUBSUBDIR_STEP)
	os.makedirs(structure_dir)
	os.makedirs(step_dir)

def save_fold(C, pout):
	with open(pout, 'w') as fout:
		for c in C:
			fout.write(f'{c[0]},{c[1]},{c[2]}\n')

# fold Maintains a self avoiding fold by iterating through the protein sequence and making a step 
# in a random direction at each amino acid. Returns a list of amino acids with updated coordinates.
def foldRandom(hpseq):
	# Initialize chain at origin
	coords = [(0, 0, 0)] * len(hpseq)
	occupied = {coords[0]}
	
	# while the iterator has not reached the length of the protein: 
	# create a candidate step and check validity BEFORE appending
	idx = 1
	while idx < len(hpseq):

		last_coord = coords[idx-1]
		moves = []
		for uv in UNITVECTORS:
			new_coord = tuple(c + u for c, u in zip(last_coord, uv))
			# valid moves are those that do not collide with occupied sites 
			if new_coord not in occupied:
				moves += [new_coord]
		
		# Goback if stuck — backtrack multiple steps to escape dead ends
		if not any(moves):
			backtrack = min(idx, random.randint(1, max(1, idx // 2)))
			for _ in range(backtrack):
				idx -= 1
				occupied.discard(coords[idx])
		else:
			move = random.choice(moves)
			coords[idx] = move
			occupied.add(move)
			idx += 1
		
	return Protein(hpseq, coords)

def manhattan(a, b) -> int:
    return abs(a[0] - b[0]) + abs(a[1] - b[1]) + abs(a[2] - b[2])

# energy Calculates total energy of chain
def energy(protein):
    energy = 0
    for i in range(len(protein.seq)):
        # range through non-bonded amino acids after i to avoid double-counting
        for j in range(i+2, len(protein.seq)):
            # see if both 'H'
            if protein.seq[i] == 'H' and protein.seq[j] == 'H':
				# adjacent
                if manhattan(protein.coords[i], protein.coords[j]) == 1:
                    energy += PENALTY

    return energy

# randomFoldSampler Executes numRuns simulations, where each run is a randomly folded valid protein
# structure. It compares the energy of each structure, and returns the amino acid sequence with the 
# best/lowest energy. This will provide a baseline to demonstrate the efficiency of Simulated Annealing.
def randomFoldSampler(seq):
	best_energy = float('inf')
	best_fold = None
	all_energies = []
	
	for _ in range(NUMRUNS):
		curr_fold = foldRandom(seq)
		curr_energy = energy(curr_fold)
		all_energies += [curr_energy]
		if curr_energy < best_energy:
			best_energy = curr_energy
			best_fold = curr_fold
	
	# Output energies of all random fold structures to txt file
	with open(os.path.join(OUT_PATH, OUT_SUBDIR_ENERGY, 'MC_energies.txt'), 'w') as fout:
		fout.write(','.join(f'Run{rdx}' for rdx in range(NUMRUNS)) + '\n')
		fout.write(','.join(f'{energy}' for energy in all_energies))

	# Output (best-only) random fold structure
	save_fold(best_fold.coords, os.path.join(OUT_PATH, OUT_SUBDIR_STRUCTURE, 'MC_fold.txt'))
	
def edges(chain):
    return tuple(
        (chain[i + 1][0] - chain[i][0],
         chain[i + 1][1] - chain[i][1],
         chain[i + 1][2] - chain[i][2])
        for i in range(len(chain) - 1)
    )

# True when *pert* equals *orig* up to any cube-symmetry + translation
def is_rigid_transform(orig, pert):
    e1, e2 = edges(orig), edges(pert)

    for perm in permutations(range(3)):
        for signs in product((-1, 1), repeat=3):
            mat = tuple(
                tuple(signs[i] if perm[i] == j else 0 for j in range(3))
                for i in range(3)
            )
            if tuple(tuple(sum(mat[i][j] * v[j] for j in range(3)) for i in range(3)) for v in e1) == e2:
                return True

    return False

# Pop frames from *stack* until we find one with remaining candidates.
# Restores each undone position in the chain.  Returns True if a frame
# with alternatives was found, False if the stack is exhausted. 
def goback(C, stack):
    while stack:
        nxt, old_pos, remaining = stack.pop()
        # undo — O(1)
        C[nxt] = old_pos

        if remaining:
            # re-push with next candidate
            stack.append((nxt, old_pos, remaining[1:]))
            C[nxt] = remaining[0]
            return True

    return False

def pullchain(C, mdx, pdx):    
    # stack entries: (nxt_index, old_pos, remaining_candidates)
    stack = []
    cur = mdx

    while True:
        nxt = cur + pdx
        if nxt < 0 or nxt >= len(C):
            return True                              # reached a terminus
        if manhattan(C[cur], C[nxt]) == 1:
            return True                              # link already intact

        occupied = set(C)
        occupied.discard(C[nxt])                 # site will be vacated

        cands = []
        for p in UNITVECTORS:
            cand = tuple(cdx + vdx for cdx, vdx in zip(C[cur], p))
            if cand not in occupied:
                cands += [cand]
        if not cands:
            if not goback(C, stack):
                return False
            cur = stack[-1][0]
            continue

        old = C[nxt]
        cands.sort(key=lambda c: (manhattan(c, old), c))

        # push frame: record where we're about to change, what was there,
        # and which candidates remain to try
        stack.append((nxt, old, cands[1:]))
        C[nxt] = cands[0]
        cur = nxt

def perturb(C, mdx):
    uvs = list(UNITVECTORS)
    random.shuffle(uvs)
    for unitvector in uvs:
        p = tuple(cdx + vdx for cdx, vdx in zip(C[mdx], unitvector))
        
        # new site must be empty (the pulled monomer's old site is vacated)
        if p in set(C) - {C[mdx]}:
            continue
        candidate = list(C)
        candidate[mdx] = p
        
        # fix connectivity toward the tail, then toward the head
        if not pullchain(candidate, mdx, +1):
            continue
        if not pullchain(candidate, mdx, -1):
            continue
        
        n = len(candidate)
        # --- validity checks ---
        if any(manhattan(candidate[i], candidate[i + 1]) != 1 for i in range(n - 1)):
            continue
        if len(set(candidate)) != n:                     # self-avoidance
            continue
        if candidate == list(C):                     # no change
            continue
        if is_rigid_transform(C, candidate):        # trivial transform
            continue

        return candidate
    
    return None


# randNeighbor Searches for a random valid "neighbor" of the given peptide structure
# by a pull operation on a random monomer.
def randNeighbor(candidate):
	# Try to perturb each monomer (excluding ends)
	indices = list(range(1, len(candidate.seq)-1))
	random.shuffle(indices)
	for i in indices:
		perturbed = perturb(candidate.coords, i)
		if perturbed is not None:
			return Protein(candidate.seq, perturbed)
	return None

# simulatedAnnealingSampler Uses a simulated annealing technique to explore "neighboring structures" of peptides.
# It initializes a randomly folded valid protein, and perturbs this initial structure at a random
# position in the sequence, accepting the perturbed structure with decreasing probability over time,
# until we have not changed our current structure for M iterations. It compares energies of viable 
# accepted structures and returns the peptide structure with the best energy. It generates files 
# for analysis and visualization of the simulated annealing process, including energies of accepted 
# neighboring structures, and the optimal fold structure at each run.
def simulatedAnnealingSampler(seq):
	"""Simulated Annealing Sampler for HP model protein folding problem.
	Input: seq: list of 'H' and 'P' characters representing the amino acid sequence of the protein.
	"""

	starttemp = 10 * len(seq)
	
	all_opt_energies = []

	for rdx in range(NUMRUNS):
		temp = starttemp
		rate = float(starttemp)/float(COOLRATE)
		boltzmann = 0.001987

		currentFold = foldRandom(seq)
		current_energy = energy(currentFold)

		# Track the current working solution separately from the global best
		bestFold = currentFold
		best_energy = current_energy

		accepted_energies = [best_energy]
		steps = 0
		accepted_steps = [steps]

		m = 0

		while m < M:
			steps += 1
			print(f'rdx: {rdx}, m: {m}, step: {steps}, starttemp:{starttemp}, temp={temp}')

			nFold = randNeighbor(currentFold)

			if nFold is not None:
				neighbor_energy = energy(nFold)

				if neighbor_energy < current_energy:
					accepted_energies += [neighbor_energy]
					accepted_steps += [steps] # track which step we accepted this energy on
					current_energy = neighbor_energy
					currentFold = nFold
					m = 0  # reset stagnation — we improved

					if neighbor_energy < best_energy:
						best_energy = neighbor_energy
						bestFold = nFold

				else:
					d = neighbor_energy - current_energy
					if temp > 0:
						accept = pow(math.e, -1*(d)/(boltzmann*temp)) # Calculate acceptance value using Metropolis algorithm
					else:
						accept = 0
                    
					rand_num = random.random() #random number between 0 and 1

					if rand_num < accept:
						accepted_energies += [neighbor_energy]
						accepted_steps += [steps] # track which step we accepted this energy on
						current_energy = neighbor_energy
						currentFold = nFold
						m = 0  # reset stagnation — we accepted a move
					else:
						m += 1
			else:
				m += 1

			# Always cool down — guarantees convergence
			temp = max(temp - rate, 0)
		
		with open(os.path.join(OUT_PATH, OUT_SUBDIR_ENERGY, OUT_SUBSUBDIR_STEP, f'SA_accepted_energies_run{rdx}.txt'), 'w') as fout:
			fout.write("Step,Energy\n")
			fout.write('\n'.join(f'{sdx},{energy}' for sdx, energy in zip(accepted_steps, accepted_energies)))
		
		all_opt_energies += [best_energy]

		# Output optimal structure of this run
		save_fold(bestFold.coords, os.path.join(OUT_PATH, OUT_SUBDIR_STRUCTURE, f'SA_fold({rdx}).txt'))
		
	# Output energies of all optimal structures to txt file
	with open(os.path.join(OUT_PATH, OUT_SUBDIR_ENERGY, 'SA_energies_opt.txt'), 'w') as fout:
		fout.write(','.join(f'Run{rdx}' for rdx in range(NUMRUNS)) + '\n')
		fout.write(','.join(f'{energy}' for energy in all_opt_energies))

if __name__ == "__main__":

	parser = argparse.ArgumentParser(prog='SimulatedAnnealing4ProteinPrediction',description='Simulated Annealing Sampler for HP model protein folding problem.')
	parser.add_argument('-n', '--numruns', type=int, default=NUMRUNS, help='Number of runs for simulated annealing')
	parser.add_argument('-m', '--stagnantion', type=int, default=M, help='Maximum number of steps for each run')
	parser.add_argument('-r', '--coolrate', type=float, default=COOLRATE, help='Cooling rate for simulated annealing')
	parser.add_argument('-p', '--penalty', type=float, default=PENALTY, help='Penalty for hydrophobic interactions')
	parser.add_argument('-o', '--outpath', type=str, default=OUT_PATH, help='Output directory for results')
	
	args = parser.parse_args()

	NUMRUNS = args.numruns
	M = args.stagnantion
	COOLRATE = args.coolrate
	PENALTY = abs(args.penalty)*-1
	OUT_PATH = args.outpath

	random.seed(RANDOM_SEED+NUMRUNS+M+int(COOLRATE)+int(PENALTY))

	start = time.time()

	hp_seq = get_hpseq()

	setup_dirs()

	# Run random fold sampler to get baseline energy and fold structure
	randomFoldSampler(hp_seq)
	
	# Run simulated annealing sampler to get optimal energy and fold structure
	simulatedAnnealingSampler(hp_seq)
	
	print(f'\nRuntime = {(time.time()-start)/60} min')
