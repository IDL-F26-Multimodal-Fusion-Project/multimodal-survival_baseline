"""
Apply the fixes needed to train the SurvPath WSI / multimodal baselines. Run from the repo root:

    python apply_wsi_fixes.py            # apply (safe to run again; already-applied edits are skipped)
    python apply_wsi_fixes.py --check    # only report what would change

What it changes
 1. utils/core_utils.py      - missing models/model_motcat import no longer crashes everything
 2. datasets/dataset_survival.py - unused dgl / networkx imports made optional
 3. models/model_MLPOmics.py - no forced .cuda() (CPU runs)
 4. main.py                  - NameError (start/end) when running a subset of folds
 5. ABMIL / TMIL / DeepMISL / MCATPathways / SurvPath(+nystrom) - patch-feature input size is
    taken from --encoding_dim (768 = CTransPath, 1024 = UNI) instead of a hard-coded 1024
 6. --fix_omics_alignment flag: SurvPath and MCAT look omics up by case_id instead of by row
    position (the released code pairs patients with the wrong omics). Default OFF = released behaviour.
"""
import argparse
import os
import re
import sys

EDITS = []  # (file, description, old, new)


def edit(path, desc, old, new):
    EDITS.append((path, desc, old, new))


# 1. motcat import (first entry handles a line you already commented out by hand)
edit("utils/core_utils.py", "guard missing model_motcat import (was commented out)",
     "# from models.model_motcat import MCATPathwaysMotCat\n",
     "try:\n    from models.model_motcat import MCATPathwaysMotCat\nexcept ImportError:  # file is missing from the release\n    MCATPathwaysMotCat = None\n")
edit("utils/core_utils.py", "guard missing model_motcat import",
     "from models.model_motcat import MCATPathwaysMotCat\n",
     "try:\n    from models.model_motcat import MCATPathwaysMotCat\nexcept ImportError:  # file is missing from the release\n    MCATPathwaysMotCat = None\n")
# 2. dgl / networkx
edit("datasets/dataset_survival.py", "optional dgl import", "\nimport dgl \n", "\ntry:\n    import dgl  # unused\nexcept ImportError:\n    dgl = None\n")
edit("datasets/dataset_survival.py", "optional networkx import", "\nimport networkx as nx\n", "\ntry:\n    import networkx as nx  # unused\nexcept ImportError:\n    nx = None\n")
# 3. MLPOmics cuda
edit("models/model_MLPOmics.py", "remove forced self.cuda()", "        self.cuda()\n", "")
edit("models/model_MLPOmics.py", "remove forced .cuda() on inputs", ".float().cuda().squeeze()", ".float().squeeze()")
# 4. main.py
edit("main.py", "fix start/end NameError", ".format(start, end)", ".format(args.k_start, args.k_end)")

# 5. WSI input dim
for f in ["models/model_ABMIL.py", "models/model_TMIL.py"]:
    edit(f, "add wsi_dim argument", 'dim_per_path_2=64, device="cpu"):', 'dim_per_path_2=64, device="cpu", wsi_dim=1024):')
    edit(f, "use wsi_dim", 'self.size_dict_path = {"small": [1024, 256, 256], "big": [1024, 512, 384]}',
         'self.size_dict_path = {"small": [wsi_dim, 256, 256], "big": [wsi_dim, 512, 384]}')
edit("models/model_DeepMISL.py", "add wsi_dim argument", 'dim_per_path_2=64, device="cpu", n_classes=4):',
     'dim_per_path_2=64, device="cpu", n_classes=4, wsi_dim=1024):')
edit("models/model_DeepMISL.py", "use wsi_dim", 'self.size_dict_path = {"small": [1024, 512, 256], "big": [1024, 512, 384]}',
     'self.size_dict_path = {"small": [wsi_dim, 512, 256], "big": [wsi_dim, 512, 384]}')
edit("models/model_MCATPathways.py", "add wsi_dim argument",
     "model_size_wsi: str='small', model_size_omic: str='small', dropout=0.25):",
     "model_size_wsi: str='small', model_size_omic: str='small', dropout=0.25, wsi_dim=1024):")
edit("models/model_MCATPathways.py", "use wsi_dim", 'self.size_dict_WSI = {"small": [1024, 256, 256], "big": [1024, 512, 384]}',
     'self.size_dict_WSI = {"small": [wsi_dim, 256, 256], "big": [wsi_dim, 512, 384]}')
cu = "utils/core_utils.py"
for model in ["ABMIL", "DeepMISL", "TMIL"]:
    pass
edit(cu, "pass wsi_dim to ABMIL/DeepMISL/TMIL",
     '            "fusion":args.fusion\n        }\n\n        model = ABMIL(**model_dict)',
     '            "fusion":args.fusion, "wsi_dim": args.encoding_dim\n        }\n\n        model = ABMIL(**model_dict)')
edit(cu, "pass wsi_dim to DeepMISL",
     '            "fusion":args.fusion\n        }\n\n        model = DeepMISL(**model_dict)',
     '            "fusion":args.fusion, "wsi_dim": args.encoding_dim\n        }\n\n        model = DeepMISL(**model_dict)')
edit(cu, "pass wsi_dim to TMIL",
     '            "fusion":args.fusion\n        }\n\n        model = TMIL(**model_dict)',
     '            "fusion":args.fusion, "wsi_dim": args.encoding_dim\n        }\n\n        model = TMIL(**model_dict)')
edit(cu, "pass wsi_dim to MCAT",
     "model_dict = {'fusion': args.fusion, 'omic_sizes': args.omic_sizes, 'n_classes': args.n_classes}",
     "model_dict = {'fusion': args.fusion, 'omic_sizes': args.omic_sizes, 'n_classes': args.n_classes, 'wsi_dim': args.encoding_dim}")
edit(cu, "pass wsi dim to SurvPath",
     "model_dict = {'omic_sizes': args.omic_sizes, 'num_classes': args.n_classes}",
     "model_dict = {'omic_sizes': args.omic_sizes, 'num_classes': args.n_classes, 'wsi_embedding_dim': args.encoding_dim}")
edit(cu, "clear error if MOTCat is requested",
     "        model = MCATPathwaysMotCat(**model_dict)",
     "        if MCATPathwaysMotCat is None:\n            raise NotImplementedError('models/model_motcat.py is not in the released SurvPath code')\n        model = MCATPathwaysMotCat(**model_dict)")

# 6. alignment flag
edit("utils/process_args.py", "add --fix_omics_alignment",
     "    parser.add_argument('--use_nystrom'",
     "    parser.add_argument('--fix_omics_alignment', action='store_true', default=False,\n"
     "                        help='SurvPath/MCAT: look up omics by case_id (released code uses row position, which mismatches patients)')\n"
     "    parser.add_argument('--use_nystrom'")
ds = "datasets/dataset_survival.py"
edit(ds, "pass flag to SurvivalDataset", "            sample=sample\n            )",
     "            sample=sample,\n            fix_alignment=getattr(args, 'fix_omics_alignment', False),\n            )")
edit(ds, "SurvivalDataset accepts flag", "        sample=True,\n        ): \n",
     "        sample=True,\n        fix_alignment=False,\n        ): \n")
edit(ds, "store flag", "        self.sample = sample\n",
     "        self.sample = sample\n        self.fix_alignment = fix_alignment\n")
edit(ds, "add case_id-based omics row helper", "    def _get_valid_cols(self):",
     "    def _omics_row(self, idx, case_id):\n"
     "        df = self.omics_data_dict[\"rna\"]\n"
     "        if self.fix_alignment:\n"
     "            return df[df[\"temp_index\"] == case_id].iloc[0]\n"
     "        return df.iloc[idx]  # released behaviour (row position; misaligned)\n\n"
     "    def _get_valid_cols(self):")
for i in range(6):
    edit(ds, f"MCAT omic{i+1} via helper",
         f'omic{i+1} = torch.tensor(self.omics_data_dict["rna"][self.omic_names[{i}]].iloc[idx])',
         f'omic{i+1} = torch.tensor(self._omics_row(idx, case_id)[self.omic_names[{i}]].values.astype("float32"))')
edit(ds, "SurvPath omics via helper",
     'omic_list.append(torch.tensor(self.omics_data_dict["rna"][self.omic_names[i]].iloc[idx]))',
     'omic_list.append(torch.tensor(row[self.omic_names[i]].values.astype("float32")))')
edit(ds, "SurvPath row lookup once per sample", "            omic_list = []\n",
     "            omic_list = []\n            row = self._omics_row(idx, case_id)\n")


# edits you may already have made by hand (e.g. commented the line out)
ALREADY = {
    "optional dgl import": ["# import dgl"],
    "optional networkx import": ["# import networkx"],
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    if not os.path.exists("main.py") or not os.path.isdir("models"):
        sys.exit("Run this from the repo root (the folder with main.py).")
    cache, changed, skipped, missing = {}, 0, 0, []
    for path, desc, old, new in EDITS:
        if path not in cache:
            with open(path, newline="") as fh:
                cache[path] = fh.read()
        txt = cache[path]
        crlf = "\r\n" in txt
        o, n = (old.replace("\n", "\r\n"), new.replace("\n", "\r\n")) if crlf else (old, new)
        done = (n and n in txt) or any(alt in txt for alt in ALREADY.get(desc, []))
        if done:
            skipped += 1
        elif o in txt:
            cache[path] = txt.replace(o, n)
            changed += 1
            print(f"  apply  {path}: {desc}")
        elif not n or "(was commented out)" in desc:
            skipped += 1  # removal already done / optional variant
        else:
            missing.append(f"{path}: {desc}")
    if not a.check:
        for path, txt in cache.items():
            with open(path, "w", newline="") as fh:
                fh.write(txt)
    print(f"\n{changed} edits {'to apply' if a.check else 'applied'}, {skipped} already present.")
    if missing:
        print("Could not find the expected code for (check these by hand):")
        for m in missing:
            print("   -", m)


if __name__ == "__main__":
    main()
