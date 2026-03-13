import argparse
import math
import os
import re
import time

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.lines import Line2D

import proteomics

CURRTIME = time.strftime('%Y%m%d%H%M%S')
OUT_DIR = f'output_study_{CURRTIME}'
OUT_SUBDIR_ENERGY = 'energies'
OUT_SUBDIR_STRUCTURE = 'structures'
OUT_SUBSUBDIR_STEP = 'steps'
OUT_SUBDIR_PLOT = 'plots'

plt.rcParams['savefig.dpi'] = 300

# ── Utility I/O ──────────────────────────────────────────────────────

def setup_dirs(out_dir):
	os.makedirs(os.path.join(out_dir, OUT_SUBDIR_PLOT), exist_ok=True)

def get_hpseq():
	with open('HPseq.txt', 'r') as f:
		_, hp_seq = f.read().strip().split('\n')
		return hp_seq

def get_energies(energies_path):
	if not os.path.exists(energies_path):
		print(f"Error: {energies_path} does not exist.")
		return None
	with open(energies_path, 'r') as f:
		lines = f.read().strip().split('\n')
		return [int(float(ldx)) for ldx in lines[1].split(',')]  # skip header

def get_structure(structure_path):
	if not os.path.exists(structure_path):
		print(f"Error: {structure_path} does not exist.")
		return None
	with open(structure_path, 'r') as f:
		return np.array([[float(val) for val in ldx.split(',')] for ldx in f.read().strip().split('\n')])

def get_rmsd(rmsd_path):
	if not os.path.exists(rmsd_path):
		print(f"Error: {rmsd_path} does not exist.")
		return None
	with open(rmsd_path, 'r') as f:
		lines = f.read().strip().split('\n')
		return [float(ldx) for ldx in lines[1].split(',')]  # skip header

def get_idxs(energies):
	sorted_idxs = np.argsort(energies)
	midpoint = len(energies) / 2
	if midpoint <= 4.5:  # ≤9 runs → return all sorted
		return sorted_idxs
	return np.concatenate((sorted_idxs[:3], sorted_idxs[int(midpoint)-1:int(midpoint)+2], sorted_idxs[-3:]))

def get_subtitle(config):
	num_runs  = re.search(r'N(\d+)', config).group(1)
	cutoff    = re.search(r'M(\d+)', config).group(1)
	cool_rate = re.search(r'R(\d+)', config).group(1)
	penalty   = re.search(r'P(\d+)', config).group(1)
	return (f'Number of runs={num_runs}\nStagnation limit={cutoff}\n'
			f'Cooling rate={cool_rate}\nPenalty value=-{penalty}')

def get_config_label(pin):
	"""Human-readable label: uses NxMxRxP pattern if present, else the path."""
	m = re.search(r'N\d+M\d+R\d+P\d+', pin)
	if m:
		return get_subtitle(m.group(0)).replace('\n', ', ').replace(', Cooling', '\nCooling')
	return pin

def read_config_data(pin):
	"""Return (energies_mc, energies_sa, rmsd_scores) for one config dir."""
	energy_dir = os.path.join(pin, OUT_SUBDIR_ENERGY)
	energies_mc = get_energies(os.path.join(energy_dir, 'MC_energies.txt'))
	energies_sa = get_energies(os.path.join(energy_dir, 'SA_energies_opt.txt'))
	rmsd_path = os.path.join(pin, 'rmsd.txt')
	rmsd_scores = None
	if os.path.exists(rmsd_path):
		rmsd_scores = get_rmsd(rmsd_path)
	return energies_mc, energies_sa, rmsd_scores

def compute_grid(n):
	"""Return (rows, cols) for *n* items, preferring 2 columns."""
	if n <= 0:
		return 0, 0
	cols = min(2, n)
	rows = math.ceil(n / cols)
	return rows, cols

def _ensure_2d(arr, rows, cols):
	"""Make a subfigures / axes array consistently 2-D."""
	arr = np.asarray(arr, dtype=object)
	if arr.ndim == 0:
		return arr.reshape(1, 1)
	if rows == 1:
		return arr.reshape(1, -1)
	if cols == 1:
		return arr.reshape(-1, 1)
	return arr

# ── Subfigure-level panel helpers (used by combined plots) ───────────

def plot_scores_panel(energies_mc, energies_sa, rmsd_scores, subfig,
					  legend_fig=None):
	axs = subfig.subplots(1, 2)
	df = pd.DataFrame({'energies_mc': energies_mc, 'energies_sa': energies_sa})
	sns.histplot(df, element='step', ax=axs[0])
	axs[0].set_title("Energy Distributions")
	axs[0].set_xlabel("Energy Score")
	leg = axs[0].get_legend()
	if leg:
		leg.set_visible(False)
	if legend_fig is not None and leg:
		legend_fig.legend(leg.legend_handles, df.columns, loc='center')
		legend_fig.suptitle("Scores Legend")
	if rmsd_scores is not None:
		df2 = pd.DataFrame({'energy': energies_sa, 'RMSD': rmsd_scores})
		sns.regplot(data=df2, x='energy', y='RMSD', ax=axs[1])
		corr = np.corrcoef(energies_sa, rmsd_scores)
		axs[1].set_title(f'correlation = {round(corr[0, 1], 4)}')
	subfig.suptitle("Scores", fontsize='large')

MAX_LEGEND_HANDLES = 10

def _limit_handles(ax):
	"""Return (handles, labels) limited to MAX_LEGEND_HANDLES."""
	handles, labels = ax.get_legend_handles_labels()
	return handles[:MAX_LEGEND_HANDLES], labels[:MAX_LEGEND_HANDLES]

def plot_acceptances_panel(data_dir, subfig, legend_fig=None):
	ax = subfig.subplots()
	steps_dir = os.path.join(data_dir, OUT_SUBDIR_ENERGY, OUT_SUBSUBDIR_STEP)
	for run_dx in range(len(os.listdir(steps_dir))):
		fpath = os.path.join(steps_dir, f'SA_accepted_energies_run{run_dx}.txt')
		with open(fpath, 'r') as f:
			lines = f.read().strip().split('\n')
			energies = np.array([edx.split(',') for edx in lines[1:]], dtype=float)
		ax.plot(energies[:, 0], energies[:, 1], label=f'Run {run_dx}')
	ax.set_xlabel("step", fontsize='small')
	ax.set_ylabel("energy score", fontsize='small')
	ax.set_title("Acceptances")
	if legend_fig is not None:
		handles, labels = _limit_handles(ax)
		legend_fig.legend(handles, labels, loc='center', ncol=len(handles), fontsize='small')
		legend_fig.suptitle("Acceptances Legend")

def plot_structures_panel(hpseq, energies_mc, energies_sa, data_dir, subfig,
						  legend_fig=None):
	axs = subfig.subplots(1, 3, subplot_kw=dict(projection='3d'))
	cs = [(1, 0, 0, 0.5) if pdx == 'H' else (0, 0, 1, 0.5) for pdx in hpseq]

	# Best SA
	edx = energies_sa.index(min(energies_sa))
	s = get_structure(os.path.join(data_dir, OUT_SUBDIR_STRUCTURE, f'SA_fold({edx}).txt'))
	axs[0].plot(s[:, 0], s[:, 1], s[:, 2], c='0', marker='o')
	axs[0].scatter(s[:, 0], s[:, 1], s[:, 2], c=cs)
	axs[0].set_title(f'Best (run {edx})\nEnergy = {energies_sa[edx]}', fontsize='medium')

	# Worst SA
	edx = energies_sa.index(max(energies_sa))
	s = get_structure(os.path.join(data_dir, OUT_SUBDIR_STRUCTURE, f'SA_fold({edx}).txt'))
	axs[1].plot(s[:, 0], s[:, 1], s[:, 2], c='0', marker='o')
	axs[1].scatter(s[:, 0], s[:, 1], s[:, 2], c=cs)
	axs[1].set_title(f'Worst (run {edx})\nEnergy = {energies_sa[edx]}', fontsize='medium')

	# Best MC (random)
	edx = energies_mc.index(min(energies_mc))
	s = get_structure(os.path.join(data_dir, OUT_SUBDIR_STRUCTURE, 'MC_fold.txt'))
	axs[2].plot(s[:, 0], s[:, 1], s[:, 2], c='0', marker='o')
	axs[2].scatter(s[:, 0], s[:, 1], s[:, 2], c=cs)
	axs[2].set_title(f'Best Random (run {edx})\nEnergy = {energies_mc[edx]}', fontsize='medium')

	subfig.suptitle("Structural ranges")
	if legend_fig is not None:
		legend_fig.legend(handles=[
			Line2D([0], [0], marker='o', color='r', label='H', markerfacecolor='r'),
			Line2D([0], [0], marker='o', color='b', label='P', markerfacecolor='b'),
		], loc='center')
		legend_fig.suptitle("Structure Legend")

# ── Individual configuration plots ───────────────────────────────────

def plot_structure(structure, hpseq, save_path, title, energy):
	fig = plt.figure()
	ax = fig.add_subplot(111, projection='3d')
	ax.plot(structure[:, 0], structure[:, 1], structure[:, 2], c='0', marker='o')
	cs = [(1, 0, 0, 0.5) if pdx == 'H' else (0, 0, 1, 0.5) for pdx in hpseq]
	ax.scatter(structure[:, 0], structure[:, 1], structure[:, 2], c=cs, s=100)
	ax.set_title(f'{title}\nEnergy Score = {energy}')
	plt.tight_layout()
	plt.savefig(os.path.join(save_path, title))
	plt.close()

def plot_run(out_dir, hpseq):
	"""Generate standalone plots for a single configuration directory."""
	energies_mc, energies_sa, _ = read_config_data(out_dir)
	plot_dir = os.path.join(out_dir, OUT_SUBDIR_PLOT)

	# Distribution overlay
	dists_path = os.path.join(plot_dir, 'distributions')
	if not os.path.exists(f'{dists_path}.png'):
		plt.figure()
		df = pd.DataFrame({'energies_mc': energies_mc, 'energies_sa': energies_sa})
		sns.histplot(df, element='step')
		plt.title("Distribution of energy scores for MC and SA")
		plt.savefig(dists_path)
		plt.close()

	# Acceptances
	acc_path = os.path.join(plot_dir, 'accepted_energies')
	if not os.path.exists(f'{acc_path}.png'):
		fig = plt.figure()
		plot_acceptances_panel(out_dir, fig)
		ax = fig.axes[0]
		handles, labels = _limit_handles(ax)
		ax.legend(handles, labels, loc='upper right', fontsize='xx-small')
		plt.suptitle("Accepted neighbor scores", fontsize='xx-large')
		plt.savefig(acc_path)
		plt.close()

	# MC fold
	mc_fold = get_structure(os.path.join(out_dir, OUT_SUBDIR_STRUCTURE, 'MC_fold.txt'))
	if not os.path.exists(os.path.join(plot_dir, 'MC_fold.png')):
		plot_structure(mc_fold, hpseq, plot_dir, 'MC_fold', min(energies_mc))
	cif_path = os.path.join(out_dir, OUT_SUBDIR_STRUCTURE, 'MC_fold.cif')
	if not os.path.exists(cif_path):
		proteomics.output_cif(mc_fold, cif_path)
	cif_scaled_path = os.path.join(out_dir, OUT_SUBDIR_STRUCTURE, 'MC_fold(scaled).cif')
	if not os.path.exists(cif_scaled_path):
		opt_fold_scaled = proteomics.scale(mc_fold.copy())
		proteomics.output_cif(opt_fold_scaled, cif_scaled_path)

	# SA folds
	sa_folds = [get_structure(os.path.join(out_dir, OUT_SUBDIR_STRUCTURE, f'SA_fold({i}).txt'))
				for i in range(len(energies_sa))]
	idxs = get_idxs(energies_sa)
	for idx in idxs:
		save_file = os.path.join(plot_dir, f'SA_fold({idx}).png')
		if not os.path.exists(save_file):
			plot_structure(sa_folds[idx], hpseq, plot_dir, f'SA_fold({idx})', energies_sa[idx])
	
	# Write optimal SA fold as CIF for proteomics analysis
	cif_path = os.path.join(out_dir, OUT_SUBDIR_STRUCTURE, f'SA_fold({idxs[0]}).cif')
	if not os.path.exists(cif_path):
		proteomics.output_cif(sa_folds[idxs[0]], cif_path)
	cif_scaled_path = os.path.join(out_dir, OUT_SUBDIR_STRUCTURE, f'SA_fold({idxs[0]})(scaled).cif')
	if not os.path.exists(cif_scaled_path):
		opt_fold_scaled = proteomics.scale(sa_folds[idxs[0]].copy())
		proteomics.output_cif(opt_fold_scaled, cif_scaled_path)


	# Compare performances
	if not os.path.exists(os.path.join(out_dir, 'RMSD_quark-mc-sa.txt')):
		proteomics.CompareModels(mc_fold, sa_folds[idxs[0]], out_dir)
	
	rmsd_path = os.path.join(out_dir,'rmsd.txt')
	if not os.path.exists(rmsd_path):
		rmsd_scores = proteomics.CompareScoring(sa_folds)
		with open(rmsd_path, 'w') as fout:
			fout.write(','.join([f'Run{rdx}' for rdx in range(len(rmsd_scores))])+'\n')
			fout.write(','.join([f'{rdy}' for rdy in rmsd_scores])+'\n')
    
	# Correlation
	corr_path = os.path.join(plot_dir, 'correlation-regression.png')
	if not os.path.exists(corr_path):
		if rmsd_scores is None:
			with open(rmsd_path, 'r') as f:
				lines = f.read().strip().split('\n')
				rmsd_scores = [float(ldx) for ldx in lines[1].split(',')]  # skip header

		plt.figure()
		df = pd.DataFrame({'energy': energies_sa, 'RMSD': rmsd_scores})
		g = sns.JointGrid(data=df, x='energy', y='RMSD')
		g = g.plot_joint(sns.regplot, color="xkcd:muted blue")
		g = g.plot_marginals(sns.histplot, color="xkcd:bluey grey")
		corr = np.corrcoef(energies_sa, rmsd_scores)
		plt.suptitle(f"Correlation between scores\nr = {corr[0,1]}", fontsize='xx-large')
		plt.tight_layout()
		plt.savefig(corr_path)
		plt.close()

# ── Study-wise combined plots (one aspect across all configs) ────────

def plot_all_acceptances(out_dirs):
	"""Grid of acceptance trajectories – one subplot per configuration."""
	n = len(out_dirs)
	rows, cols = compute_grid(n)
	save_path = os.path.join(OUT_DIR, 'acceptances')
	if os.path.exists(f'{save_path}.png'):
		return

	fig = plt.figure(figsize=(6.4 * cols, 4.8 * (rows + 0.3) * 0.5), layout='constrained')
	top_bot = fig.subfigures(2, 1, height_ratios=[1, rows * 5])
	axs = _ensure_2d(top_bot[1].subplots(rows, cols), rows, cols)

	longest_ax = None
	longest_n_runs = 0
	for idx, pin in enumerate(out_dirs):
		r, c = divmod(idx, cols)
		ax = axs[r, c]
		steps_dir = os.path.join(pin, OUT_SUBDIR_ENERGY, OUT_SUBSUBDIR_STEP)
		n_runs = len(os.listdir(steps_dir))
		for run_dx in range(n_runs):
			fpath = os.path.join(steps_dir, f'SA_accepted_energies_run{run_dx}.txt')
			with open(fpath, 'r') as f:
				lines = f.read().strip().split('\n')
				energies = np.array([edx.split(',') for edx in lines[1:]], dtype=float)
			ax.plot(energies[:, 0], energies[:, 1], label=f'Run {run_dx}')
		ax.set_xlabel("step", fontsize='small')
		ax.set_ylabel("energy score", fontsize='small')
		ax.set_title(get_config_label(pin), fontsize='large')
		if n_runs > longest_n_runs:
			longest_n_runs = n_runs
			longest_ax = ax

	for idx in range(n, rows * cols):
		r, c = divmod(idx, cols)
		axs[r, c].set_visible(False)

	fig.suptitle("Accepted neighbor scores\nacross configurations", fontsize='xx-large')
	if longest_ax is not None:
		handles, labels = _limit_handles(longest_ax)
		top_bot[0].legend(handles, labels, loc='lower center', ncol=len(handles),
						  fontsize='small')
	# top_bot[1].set_tight_layout(True)
	plt.savefig(save_path)
	plt.close()

def plot_all_structures(out_dirs, hpseq):
	"""Grid of best/worst/random structures – one row per configuration."""
	n = len(out_dirs)
	rows, cols = compute_grid(n)
	save_path = os.path.join(OUT_DIR, 'structures')
	if os.path.exists(f'{save_path}.png'):
		return

	fig = plt.figure(figsize=(6.4 * cols, 4.8 * (rows + 0.3)), layout='constrained')
	top_bot = fig.subfigures(2, 1, height_ratios=[1, rows * 5])
	subfigs = _ensure_2d(top_bot[1].subfigures(rows, cols, wspace=0.1, hspace=0.1), rows, cols)
	cs = [(1, 0, 0, 0.5) if pdx == 'H' else (0, 0, 1, 0.5) for pdx in hpseq]

	for idx, pin in enumerate(out_dirs):
		r, c = divmod(idx, cols)
		sf = subfigs[r, c]
		energies_mc, energies_sa, _ = read_config_data(pin)
		axs = sf.subplots(1, 3, subplot_kw=dict(projection='3d'))

		edx = energies_sa.index(min(energies_sa))
		s = get_structure(os.path.join(pin, OUT_SUBDIR_STRUCTURE, f'SA_fold({edx}).txt'))
		axs[0].plot(s[:, 0], s[:, 1], s[:, 2], c='0', marker='o')
		axs[0].scatter(s[:, 0], s[:, 1], s[:, 2], c=cs)
		axs[0].set_title(f'Best (run {edx})\nEnergy = {energies_sa[edx]}', fontsize='medium')

		edx = energies_sa.index(max(energies_sa))
		s = get_structure(os.path.join(pin, OUT_SUBDIR_STRUCTURE, f'SA_fold({edx}).txt'))
		axs[1].plot(s[:, 0], s[:, 1], s[:, 2], c='0', marker='o')
		axs[1].scatter(s[:, 0], s[:, 1], s[:, 2], c=cs)
		axs[1].set_title(f'Worst (run {edx})\nEnergy = {energies_sa[edx]}', fontsize='medium')

		edx = energies_mc.index(min(energies_mc))
		s = get_structure(os.path.join(pin, OUT_SUBDIR_STRUCTURE, 'MC_fold.txt'))
		axs[2].plot(s[:, 0], s[:, 1], s[:, 2], c='0', marker='o')
		axs[2].scatter(s[:, 0], s[:, 1], s[:, 2], c=cs)
		axs[2].set_title(f'Best Random (run {edx})\nEnergy = {energies_mc[edx]}', fontsize='medium')

		sf.suptitle(get_config_label(pin), fontsize='xx-large')

	legend_handles = [
		Line2D([0], [0], marker='o', color='r', label='H', markerfacecolor='r', linestyle='None'),
		Line2D([0], [0], marker='o', color='b', label='P', markerfacecolor='b', linestyle='None'),
	]
	fig.suptitle("Structural ranges\nacross configurations", fontsize=40)
	top_bot[0].legend(handles=legend_handles, loc='lower center', ncol=2,
					  fontsize='small')
	plt.savefig(save_path)
	plt.close()

def plot_all_scores(out_dirs):
	"""Grid of score distributions + RMSD correlations per configuration."""
	n = len(out_dirs)
	rows, cols = compute_grid(n)
	save_path = os.path.join(OUT_DIR, 'scores')
	if os.path.exists(f'{save_path}.png'):
		return

	fig = plt.figure(figsize=(6.4 * cols, 4.8 * (rows + 0.3)), layout='constrained')
	top_bot = fig.subfigures(2, 1, height_ratios=[1, rows * 5])
	subfigs = _ensure_2d(top_bot[1].subfigures(rows, cols, wspace=0.1, hspace=0.1), rows, cols)

	leg = None
	for idx, pin in enumerate(out_dirs):
		r, c = divmod(idx, cols)
		sf = subfigs[r, c]
		energies_mc, energies_sa, rmsd_scores = read_config_data(pin)
		axs = sf.subplots(1, 2)

		df = pd.DataFrame({'energies_mc': energies_mc, 'energies_sa': energies_sa})
		sns.histplot(df, element='step', ax=axs[0])
		axs[0].set_title("Energy Distributions")
		axs[0].set_xlabel("Energy Score")
		leg = axs[0].get_legend()
		if rmsd_scores is not None:
			df2 = pd.DataFrame({'energy': energies_sa, 'RMSD': rmsd_scores})
			sns.regplot(data=df2, x='energy', y='RMSD', ax=axs[1])
			corr = np.corrcoef(energies_sa, rmsd_scores)
			axs[1].set_title(f'correlation = {round(corr[0, 1], 4)}')

		sf.suptitle(get_config_label(pin), fontsize='xx-large')

	# scores_handles = [
	# 	Line2D([0], [0], color='C0', label='energies_mc'),
	# 	Line2D([0], [0], color='C1', label='energies_sa'),
	# ]
	top_bot[0].suptitle("Scores across configurations", fontsize=40)
	top_bot[0].legend(leg.legend_handles, ['energies_mc', 'energies_sa'], loc='lower center', ncol=2,
					  fontsize='xx-small')
	plt.savefig(save_path)
	plt.close()

# ── Combined full-results figure ─────────────────────────────────────

def plot_runs(out_dirs, hpseq):
	"""All-in-one figure: scores + acceptances + structures, one panel per config."""
	n = len(out_dirs)
	rows, cols = compute_grid(n)

	save_path = os.path.join(OUT_DIR, 'results')
	if os.path.exists(f'{save_path}.png'):
		return

	fig_w = 6.4 * (cols + 1)
	fig_h = 4.8 * rows * 1.5

	fig = plt.figure(figsize=(fig_w, fig_h), layout='constrained')
	# Top row for legends, rest for config panels
	top_bottom = fig.subfigures(2, 1, height_ratios=[1, rows * 4])
	top_bottom[0].suptitle("Legends", fontsize='x-large')
	
	legend_row = top_bottom[0].subfigures(1, 3)  # scores, acceptances, structures
	config_figs = _ensure_2d(
		top_bottom[1].subfigures(rows, cols, wspace=0.2, hspace=0.2), rows, cols
	)

	for idx, pin in enumerate(out_dirs):
		r, c = divmod(idx, cols)
		sf = config_figs[r, c]
		energies_mc, energies_sa, rmsd_scores = read_config_data(pin)

		top_bot = sf.subfigures(2, 1)
		score_acc = top_bot[0].subfigures(1, 2)

		# Only populate legend subfigures on the first iteration
		plot_scores_panel(energies_mc, energies_sa, rmsd_scores, score_acc[0],
						  legend_row[0] if idx == 0 else None)
		plot_acceptances_panel(pin, score_acc[1],
							  legend_row[1] if idx == 0 else None)
		plot_structures_panel(hpseq, energies_mc, energies_sa, pin, top_bot[1],
							 legend_row[2] if idx == 0 else None)

		sf.suptitle(get_config_label(pin), fontsize='xx-large')

	fig.suptitle("Analysis across configurations\n", fontsize=60)
	plt.savefig(save_path, bbox_inches='tight')
	plt.close()

# ── Entry point ──────────────────────────────────────────────────────

def analyze(path_list):
	hpseq = get_hpseq()

	# Per-configuration individual plots
	for pin in path_list:
		setup_dirs(pin)
		plot_run(pin, hpseq)

	# Study-wise combined plots (one aspect across all configs)
	os.makedirs(OUT_DIR, exist_ok=True)
	plot_all_acceptances(path_list)
	plot_all_structures(path_list, hpseq)
	plot_all_scores(path_list)

	# All-in-one combined figure
	plot_runs(path_list, hpseq)


if __name__ == "__main__":

	parser = argparse.ArgumentParser(description="Process a list of files.")
	parser.add_argument(
		'--outdir', '-o',
		type=str,
		default=OUT_DIR,
		help='Directory where processed data will be saved'
	)
	parser.add_argument(
		'paths',
		nargs='*',
		help='List of files to process'
	)
	args = parser.parse_args()

	if not args.paths:
		print("No files received.")
	else:
		print(f"Received files: {args.paths}")
		pins = [p for p in args.paths if os.path.isdir(p)]
		OUT_DIR = args.outdir
		analyze(pins)
	