import os
import prody

f_QUARK = 'model1_qa15349.pdb'
f_1si4 = '1SI4.cif'

def scale(coords):
    coords *= 3.8
    return coords

def CompareModels(mc_fold, sa_fold, out_dir):
    
    mc_fold_scaled = scale(mc_fold)
    
    sa_fold_scaled = scale(sa_fold)

    mc_cif, mc_cif_scaled, sa_cif, sa_cif_scaled = get_cifs([mc_fold, mc_fold_scaled, sa_fold, sa_fold_scaled])

    # Get experimental structure
    data = prody.parseMMCIF(f'{f_1si4}', chain='A')
    data = data.calpha
    
    # Get QUARK structure
    quark = prody.parsePDB(f_QUARK)
    quark = quark.calpha

    trans_quark, quark_chA, data_chA, sequid, overlap = prody.matchAlign(quark, data)
    RMSD_score_1 = prody.calcRMSD(quark_chA, data_chA)
    print(f'RMSD scores corresponding to prody.calcRMSD(quark_chA, data_chA)={RMSD_score_1}')

    trans_hp_mc, hp_mc_chA, data_chA, sequid, overlap = prody.matchAlign(mc_cif, data)
    RMSD_score_2 = prody.calcRMSD(hp_mc_chA, data_chA)
    print(f'RMSD scores corresponding to prody.calcRMSD(hp_mc_chA, data_chA)={RMSD_score_2}')

    trans_hp_mc_scaled, hp_mc_scaled_chA, data_chA, sequid, overlap = prody.matchAlign(mc_cif_scaled, data)
    RMSD_score_3 = prody.calcRMSD(hp_mc_scaled_chA, data_chA)
    print(f'RMSD scores corresponding to prody.calcRMSD(hp_mc_scaled_chA, data_chA)={RMSD_score_3}')

    trans_hp_sa, hp_sa_chA, data_chA, sequid, overlap = prody.matchAlign(sa_cif, data)
    RMSD_score_4 = prody.calcRMSD(hp_sa_chA, data_chA)
    print(f'RMSD scores corresponding to prody.calcRMSD(hp_sa_chA, data_chA)={RMSD_score_4}')

    trans_hp_sa_scaled, hp_sa_scaled_chA, data_chA, sequid, overlap = prody.matchAlign(sa_cif_scaled, data)
    RMSD_score_5 = prody.calcRMSD(hp_sa_scaled_chA, data_chA)
    print(f'RMSD scores corresponding to prody.calcRMSD(hp_sa_scaled_chA, data_chA)={RMSD_score_5}')

    with open(os.path.join(out_dir, 'RMSD_quark-mc-sa.txt'), 'w') as fout:
        fout.write(f'RMSD scores corresponding to prody.calcRMSD(quark_chA, data_chA)={RMSD_score_1}\n')
        fout.write(f'RMSD scores corresponding to prody.calcRMSD(hp_mc_chA, data_chA)={RMSD_score_2}\n')
        fout.write(f'RMSD scores corresponding to prody.calcRMSD(hp_mc_scaled_chA, data_chA)={RMSD_score_3}\n')
        fout.write(f'RMSD scores corresponding to prody.calcRMSD(hp_sa_chA, data_chA)={RMSD_score_4}\n')
        fout.write(f'RMSD scores corresponding to prody.calcRMSD(hp_sa_scaled_chA, data_chA)={RMSD_score_5}\n')
    
def CompareScoring(allFolds):
    rmsd_scores = []
    
    data = prody.parseMMCIF(f'{f_1si4}', chain='A')
    data = data.calpha
    
    allCIFs = get_cifs(allFolds)
    for fdx in allCIFs:
        trans_hp, hp_chA, data_chA, sequid, overlap = prody.matchAlign(fdx, data)
        rmsd = prody.calcRMSD(hp_chA, data_chA)
        rmsd_scores.append(rmsd)
    
    return rmsd_scores

def output_cif(coords, fname):
    # Get backbone
    bb = prody.parseMMCIF(f'{f_1si4}', chain='A')
    # Get atom group
    ag = bb.select('calpha')
    
    ag.setCoords(coords)
    prody.writeMMCIF(fname,ag)

def get_cifs(structures):
	# Get backbone
    bb = prody.parseMMCIF(f'{f_1si4}', chain='A')
    # Get atom group
    ag = bb.calpha
    ags = []
    for structure in structures:
        agx = ag.copy()
        agx.setCoords(structure)
        ags += [agx]
    return ags
