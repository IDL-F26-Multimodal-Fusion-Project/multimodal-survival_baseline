"""Re-score saved fold checkpoints on their validation set, without retraining.

Use after a change to the evaluation metrics (utils/core_utils.py:_calculate_metrics):
the trained weights are unchanged, so only the scoring is rerun. Takes the same
arguments as main.py, plus --checkpoint_dir, the folder holding s_<fold>_checkpoint.pt.
Writes summary_partial_<k_start>_<k_end>.csv under --results_dir, like main.py does.

Note: validation still samples --num_patches patches per slide at random (seeded with
--seed), so predictions, and the c-index, can differ slightly from the training run.

Usage (repo root, inside a GPU job):
    python scripts/rescore_checkpoints.py <main.py args> --k_start 1 --k_end 2 \
        --checkpoint_dir $RESULTS_ROOT/survpath_luad/fold_1/<param_code>
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import pandas as pd
import torch

from datasets.dataset_survival import SurvivalDatasetFactory
from utils.core_utils import (_extract_survival_metadata, _get_splits, _init_loaders,
                              _init_loss_function, _init_model, _summary)
from utils.general_utils import _get_start_end, _prepare_for_experiment
from utils.process_args import _process_args


def main():
    # pull our own flag out before main.py's parser sees argv
    ckpt_dir = sys.argv[sys.argv.index("--checkpoint_dir") + 1]
    i = sys.argv.index("--checkpoint_dir")
    del sys.argv[i:i + 2]

    args = _prepare_for_experiment(_process_args())
    args.dataset_factory = SurvivalDatasetFactory(
        study=args.study, label_file=args.label_file, omics_dir=args.omics_dir,
        seed=args.seed, print_info=True, n_bins=args.n_classes, label_col=args.label_col,
        eps=1e-6, num_patches=args.num_patches,
        is_mcat="coattn" in args.modality, is_survpath=args.modality == "survpath",
        type_of_pathway=args.type_of_path)

    rows = []
    for fold in _get_start_end(args):
        datasets = args.dataset_factory.return_splits(
            args, csv_path=f"{args.split_dir}/splits_{fold}.csv", fold=fold)
        train_split, val_split = _get_splits(datasets, fold, args)
        model = _init_model(args)
        state = torch.load(os.path.join(ckpt_dir, f"s_{fold}_checkpoint.pt"), map_location=args.device)
        model.load_state_dict(state)
        model.eval()
        train_loader, val_loader = _init_loaders(args, train_split, val_split)
        survival = _extract_survival_metadata(train_loader, val_loader)
        _, cindex, cindex_ipcw, BS, IBS, iauc, loss = _summary(
            args.dataset_factory, model, args.modality, val_loader, _init_loss_function(args), survival)
        print(f"fold {fold}: c-index {cindex:.4f}  IBS {IBS:.4f}")
        rows.append({"folds": fold, "val_cindex": cindex, "val_cindex_ipcw": cindex_ipcw,
                     "val_IBS": IBS, "val_iauc": iauc, "val_loss": loss, "val_BS": BS})

    out = os.path.join(args.results_dir, f"summary_partial_{args.k_start}_{args.k_end}.csv")
    pd.DataFrame(rows).to_csv(out)
    print("-->", out)


if __name__ == "__main__":
    main()
