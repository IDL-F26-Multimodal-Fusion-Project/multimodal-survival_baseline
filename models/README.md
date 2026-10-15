# models/

SurvPath's model zoo: ABMIL, TransMIL, DeepMISL, MCAT, SurvPath (plain and with Nyström
attention), and the omics-only baselines (SNN, MLP). `models/layers/` holds shared pieces
(the cross-attention module SurvPath uses to fuse pathway tokens with slide patches).

**How to run:** not run directly. `main.py` picks a model by its `--modality` flag; see
`utils/process_args.py` for the exact mapping from flag to class.

**Inputs -> outputs:** patch features + pathway/omics tensors in, a per-patient survival
risk score out. Trained and evaluated through `main.py`, not standalone.

Owner: Samuel (fusion model lane), Goodness (attention-MIL).
