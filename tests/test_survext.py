"""Quick checks for survext (CPU, synthetic data, under a minute).

    python -m pytest -q tests/test_survext.py
"""
import os
import sys

import numpy as np
import pandas as pd
import pytest
import torch

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, REPO)

from survext.data.bins import assign_bins, compute_bin_edges  # noqa: E402
from survext.data.cohort import inner_validation_split, load_cohort, load_split, stage_code  # noqa: E402
from survext.data.dataset import FoldData, SurvDataset  # noqa: E402
from survext.data.scaling import RNAScaler  # noqa: E402
from survext.eval.collect import collect  # noqa: E402
from survext.eval.metrics import evaluate, harrell_cindex  # noqa: E402
from survext.eval.stats import paired_compare  # noqa: E402
from survext.train.train_survival import run  # noqa: E402
from survext.utils.run import load_config  # noqa: E402


# ---------------------------------------------------------------- synthetic cohort
@pytest.fixture(scope="module")
def synth(tmp_path_factory):
    """60 patients, 6 hospitals, 3 pathways, a couple of patients with 2 slides."""
    root = tmp_path_factory.mktemp("repo")
    rng = np.random.default_rng(0)
    n, sites = 60, ["AA", "BB", "CC", "DD", "EE", "FF"]
    cids = [f"TCGA-{sites[i % 6]}-{i:04d}" for i in range(n)]
    genes = [f"G{i}" for i in range(30)]
    rna = pd.DataFrame(rng.normal(3, 2, (n, 30)), index=cids, columns=genes)
    risk = rna["G0"].values  # survival depends on G0 so the model has something to learn
    t = rng.exponential(30 * np.exp(-0.4 * (risk - 3))) + 0.5
    cens = (rng.random(n) < 0.5).astype(float)
    rows = []
    for i, c in enumerate(cids):
        for s in range(2 if i % 15 == 0 else 1):
            rows.append({"case_id": c, "slide_id": f"{c}-01Z-00-DX{s + 1}.svs", "age": 50 + i % 30,
                         "site": c[5:7], "survival_months": t[i], "censorship": cens[i],
                         "is_female": i % 2})
    os.makedirs(root / "meta"); os.makedirs(root / "rna"); os.makedirs(root / "splits")
    pd.DataFrame(rows).to_csv(root / "meta/labels.csv")
    rna.to_csv(root / "rna/rna_clean.csv")
    sig = pd.DataFrame({"P1": genes[:10] + [None] * 5, "P2": genes[10:25], "P3": genes[20:30] + ["NOT_A_GENE"] + [None] * 4})
    sig.to_csv(root / "meta/sig.csv", index=False)
    pd.DataFrame({"case_id": cids, "stage": ["Stage IIIA", "Stage IB", None, "Stage IV"] * 15,
                  "grade": [None] * n}).to_csv(root / "meta/clin.csv")
    comp = pd.DataFrame(1, index=genes, columns=["P1", "P2", "P3"])
    comp.to_csv(root / "meta/comps.csv")
    for k in range(3):  # hospital-held-out: 2 sites per test fold
        test = [c for c in cids if c[5:7] in sites[2 * k:2 * k + 2]]
        train = [c for c in cids if c not in test]
        pd.DataFrame({"train": pd.Series(train), "val": pd.Series(test)}).to_csv(root / f"splits/splits_{k}.csv")
    cache = {c: torch.randn(int(rng.integers(20, 80)), 16) + torch.tensor(risk[i] / 3) for i, c in enumerate(cids)}
    paths = {"label_file": str(root / "meta/labels.csv"), "rna_file": str(root / "rna/rna_clean.csv"),
             "signatures_file": str(root / "meta/sig.csv"), "clinical_file": str(root / "meta/clin.csv"),
             "split_dir": str(root / "splits")}
    return {"root": root, "paths": paths, "cache": cache, "cids": cids}


def _cohort(s):
    return load_cohort("luad", "/", paths=s["paths"])


# ---------------------------------------------------------------- data
def test_cohort_keys_and_pathways(synth):
    coh = _cohort(synth)
    assert list(coh.rna.index) == list(coh.patients.index)
    assert coh.omic_sizes == [10, 15, 10]               # unknown gene dropped, NaN ignored
    assert len(coh.slides[synth["cids"][0]]) == 2        # multi-slide patient kept together
    assert coh.patients["stage"].tolist()[:4] == [2, 0, 4, 3]


def test_stage_parsing():
    assert [stage_code(s) for s in ["Stage IA", "Stage IIB", "Stage IIIA", "Stage IV", None, "Stage X"]] == [0, 1, 2, 3, 4, 4]


def test_bins_use_training_fold_only(synth):
    coh = _cohort(synth)
    tr, te = load_split(synth["paths"]["split_dir"], 0, "/")
    fd = FoldData(coh, tr, te)
    ref = coh.patients.loc[fd.train_ids]
    np.testing.assert_allclose(fd.bin_edges, compute_bin_edges(ref["time"], ref["event"]))
    # moving a test patient's time must not change the edges
    coh.patients.loc[fd.test_ids[0], "time"] = 9999.0
    fd2 = FoldData(coh, tr, te)
    np.testing.assert_allclose(fd.bin_edges, fd2.bin_edges)
    assert fd2.bins[fd.test_ids[0]] == 3                  # out of range -> last bin
    assert set(np.unique(fd.bins.loc[fd.train_ids])) == {0, 1, 2, 3}


def test_assign_bins_edges():
    e = np.array([0.0, 10.0, 20.0, 30.0, 40.0])
    assert assign_bins([-5, 0, 9.99, 10, 39.9, 100], e).tolist() == [0, 0, 0, 1, 3, 3]


def test_global_minmax_matches_main_py():
    df = pd.DataFrame([[1.0, 5.0], [3.0, 9.0]])
    s = RNAScaler("minmax_global").fit(df)
    y = s.transform(pd.DataFrame([[1.0, 9.0], [5.0, 5.0]]))
    np.testing.assert_allclose(y.values, [[-1, 1], [0, 0]], atol=1e-6)  # one min/max for all genes


def test_patch_sampling_no_duplicates_and_padding(synth):
    coh = _cohort(synth)
    tr, te = load_split(synth["paths"]["split_dir"], 0, "/")
    fd = FoldData(coh, tr, te)
    cache = {c: torch.arange(50, dtype=torch.float32).view(50, 1).repeat(1, 4) for c in coh.patients.index}
    ds = SurvDataset(fd, fd.train_ids, None, train=True, n_patches=30, feature_cache=cache)
    x = ds[0]["wsi"]
    assert x.shape == (30, 4) and len(set(x[:, 0].tolist())) == 30           # 30 distinct patches
    ds_pad = SurvDataset(fd, fd.train_ids, None, train=True, n_patches=80, feature_cache=cache)
    x = ds_pad[0]["wsi"]
    assert x.shape == (80, 4) and float(x[50:].abs().sum()) == 0.0          # zero padding as main.py
    ds_te = SurvDataset(fd, fd.test_ids, None, train=False, n_patches=30, feature_cache=cache)
    assert ds_te[0]["wsi"].shape == (50, 4)                                  # test: all patches


def test_sampler_weights(synth):
    coh = _cohort(synth)
    tr, te = load_split(synth["paths"]["split_dir"], 0, "/")
    fd = FoldData(coh, tr, te)
    ds = SurvDataset(fd, fd.train_ids, None, train=True, need_wsi=False)
    w = ds.sampler_weights().numpy()
    cls = ds.bin * 2 + ds.censor.astype(int)
    for c in np.unique(cls):  # every (bin, censorship) class gets the same total weight
        assert np.isclose(w[cls == c].sum(), len(cls))


def test_inner_validation_holds_out_whole_hospitals(synth):
    coh = _cohort(synth)
    tr, _ = load_split(synth["paths"]["split_dir"], 0, "/")
    a, b = inner_validation_split(tr, coh.patients["site"], 0.2, seed=1)
    assert set(coh.patients.loc[a, "site"]).isdisjoint(coh.patients.loc[b, "site"])
    assert len(a) + len(b) == len(tr)


# ---------------------------------------------------------------- metrics
def test_cindex_toy_example():
    # the 5-patient example from the team notes: c-index = 6/8
    t = [6, 14, 20, 30, 40]; e = [1, 1, 0, 1, 0]; r = [0.9, 0.4, 0.7, 0.5, 0.2]
    assert np.isclose(harrell_cindex(t, e, r), 0.75)


def test_evaluate_returns_all_metrics():
    rng = np.random.default_rng(1)
    tt, te_ = rng.exponential(30, 200), rng.integers(0, 2, 200)
    t, e = rng.exponential(30, 50), rng.integers(0, 2, 50)
    t[0], e[0] = 1.0, 1
    S = np.sort(rng.random((50, 4)), axis=1)[:, ::-1]
    edges = compute_bin_edges(tt, te_)
    m = evaluate(tt, te_, t, e, -S.sum(1), S, edges)
    assert 0 <= m["cindex"] <= 1 and 0 <= m["cindex_ipcw"] <= 1 and 0 <= m["ibs"] <= 1


# ---------------------------------------------------------------- end to end
@pytest.mark.parametrize("model", ["survpath", "abmil", "snn", "survpath_ext"])
def test_train_one_fold(synth, tmp_path, model, monkeypatch):
    import survext.train.train_survival as T
    import survext.data.cohort as C
    monkeypatch.setattr(T, "default_paths", lambda cohort, ps="hallmarks": dict(synth["paths"]))
    cfg = load_config(None, [f"model={model}", "epochs=2", "n_patches=32", "wsi_dim=16", "config_id=T_" + model])
    comp = synth["paths"]["label_file"].replace("labels.csv", "comps.csv")
    real_build = T.build_model
    monkeypatch.setattr(T, "build_model", lambda *a, **k: real_build(*a, **{**k, "composition_file": comp}))
    rec = run(cfg, "luad", 0, 1, None, str(tmp_path), root="/", feature_cache=synth["cache"],
              device=torch.device("cpu"))
    assert 0 <= rec["cindex"] <= 1 and rec["n_test"] == 20
    assert os.path.exists(tmp_path / "survext" / f"T_{model}" / "luad" / "seed1" / "fold0" / "predictions.csv")
    df = collect(str(tmp_path))
    assert len(df) == 1 and df.iloc[0]["config_id"] == f"T_{model}"


def test_same_seed_same_result(synth, tmp_path, monkeypatch):
    import survext.train.train_survival as T
    monkeypatch.setattr(T, "default_paths", lambda cohort, ps="hallmarks": dict(synth["paths"]))
    cfg = load_config(None, ["model=snn", "epochs=2"])
    r1 = run(cfg, "luad", 1, 7, None, str(tmp_path / "a"), root="/", device=torch.device("cpu"))
    r2 = run(cfg, "luad", 1, 7, None, str(tmp_path / "b"), root="/", device=torch.device("cpu"))
    assert r1["cindex"] == r2["cindex"]


def test_train_clinical_tokens_end_to_end(synth, tmp_path, monkeypatch):
    import survext.train.train_survival as T
    monkeypatch.setattr(T, "default_paths", lambda cohort, ps="hallmarks": dict(synth["paths"]))
    cfg = load_config(None, ["model=survpath_ext", "clin_mode=tokens", "clin_mask_p=0.3", "clin_shuffle=true",
                             "mod_drop_p=0.2", "epochs=1", "n_patches=32", "wsi_dim=16", "config_id=T_clin"])
    rec = run(cfg, "luad", 0, 1, None, str(tmp_path), root="/", feature_cache=synth["cache"],
              device=torch.device("cpu"))
    assert 0 <= rec["cindex"] <= 1 and rec["config"]["clin_mode"] == "tokens"
    # S4: every survpath_ext run is also scored without slides and without RNA
    assert 0 <= rec["cindex_no_wsi"] <= 1 and 0 <= rec["cindex_no_rna"] <= 1
    pred = pd.read_csv(tmp_path / "survext" / "T_clin" / "luad" / "seed1" / "fold0" / "predictions.csv")
    assert {"risk_no_wsi", "risk_no_rna"} <= set(pred.columns)


def test_inner_val_and_early_stopping(synth, tmp_path, monkeypatch):
    import survext.train.train_survival as T
    monkeypatch.setattr(T, "default_paths", lambda cohort, ps="hallmarks": dict(synth["paths"]))
    base = ["model=snn", "epochs=3"]
    r0 = run(load_config(None, base), "luad", 0, 1, None, str(tmp_path / "r0"), root="/", device=torch.device("cpu"))
    iv = run(load_config(None, base + ["inner_val_frac=0.2", "config_id=IV"]), "luad", 0, 1, None,
             str(tmp_path / "iv"), root="/", device=torch.device("cpu"))
    es = run(load_config(None, base + ["inner_val_frac=0.2", "early_stopping=true", "config_id=ES"]), "luad", 0, 1,
             None, str(tmp_path / "es"), root="/", device=torch.device("cpu"))
    # default is unchanged: no validation set, last epoch tested
    assert r0["n_val"] == 0 and r0["val_cindex_best"] is None and r0["tested_epoch"] == 2
    # inner validation comes out of the training fold only; the test fold is untouched
    assert iv["n_val"] > 0 and iv["n_train"] + iv["n_val"] == r0["n_train"] and iv["n_test"] == r0["n_test"]
    log = pd.read_csv(tmp_path / "iv" / "survext" / "IV" / "luad" / "seed1" / "fold0" / "train_log.csv")
    assert "val_cindex" in log and len(log) == 3
    assert es["tested_epoch"] == es["best_epoch"] and 0 <= es["best_epoch"] <= 2
    with pytest.raises(ValueError):
        run(load_config(None, base + ["early_stopping=true"]), "luad", 0, 1, None, str(tmp_path / "bad"),
            root="/", device=torch.device("cpu"))


def _ext_batch(n_path_genes, n_patches=20, dim=16, clinical=None):
    torch.manual_seed(0)
    return {"wsi": torch.randn(1, n_patches, dim), "pathways": [torch.rand(g) for g in n_path_genes],
            "clinical": [clinical or {"age": 61.0, "is_female": 1.0, "stage": 2.0, "grade": 4.0}]}


def test_survpath_ext_off_equals_survpath():
    from survext.models.factory import build_model, forward
    sizes = [5, 7, 3]
    torch.manual_seed(3); a = build_model("survpath", sizes, 15, 4, 16)
    torch.manual_seed(3); b = build_model("survpath_ext", sizes, 15, 4, 16)
    a.eval(); b.eval()
    batch = _ext_batch(sizes)
    assert torch.allclose(forward(a, "survpath", batch, "cpu"), forward(b, "survpath_ext", batch, "cpu"))
    assert set(a.state_dict()) == set(b.state_dict())  # R0 checkpoints load into survpath_ext


@pytest.mark.parametrize("mode", ["tokens", "late"])
def test_clinical_modes(mode):
    from survext.models.factory import build_model, forward
    sizes = [5, 7, 3]
    m = build_model("survpath_ext", sizes, 15, 4, 16, clin_mode=mode)
    m.eval()
    out = forward(m, "survpath_ext", _ext_batch(sizes), "cpu")
    assert out.shape == (1, 4) and torch.isfinite(out).all()
    # the clinical values change the output; a missing age (NaN) still works
    out2 = forward(m, "survpath_ext", _ext_batch(sizes, clinical={"age": float("nan"), "is_female": 0.0,
                                                                    "stage": 0.0, "grade": 1.0}), "cpu")
    assert torch.isfinite(out2).all() and not torch.allclose(out, out2)
    if mode == "tokens":
        assert m.cross_attender.num_pathways == len(sizes) + 3


def test_modality_dropout_and_test_drop():
    from survext.models.factory import build_model, forward
    sizes = [5, 7, 3]
    torch.manual_seed(3); r0 = build_model("survpath_ext", sizes, 15, 4, 16)
    torch.manual_seed(3); m = build_model("survpath_ext", sizes, 15, 4, 16, mod_drop_p=0.3)
    # learned missing tokens start at zero and leave every other initial weight as in R0
    shared = {k: v for k, v in m.state_dict().items() if not k.startswith("miss_")}
    assert all(torch.equal(v, r0.state_dict()[k]) for k, v in shared.items())
    m.eval()
    batch = _ext_batch(sizes)
    full = forward(m, "survpath_ext", batch, "cpu")
    no_wsi = forward(m, "survpath_ext", batch, "cpu", drop="wsi")
    no_rna = forward(m, "survpath_ext", batch, "cpu", drop="rna")
    assert not torch.allclose(full, no_wsi) and not torch.allclose(full, no_rna)
    # the slide is really gone: other patches give the same output
    other = dict(batch, wsi=torch.randn(1, 33, 16))
    assert torch.allclose(no_wsi, forward(m, "survpath_ext", other, "cpu", drop="wsi"))
    # training draws: about p slide drops and p RNA drops, never both
    m.train()
    torch.manual_seed(0)
    seen = {"wsi": 0, "rna": 0}
    orig = m._remove
    m._remove = lambda which, x: (seen.__setitem__(which, seen[which] + 1), orig(which, x))[1]
    for _ in range(400):
        forward(m, "survpath_ext", batch, "cpu")
    assert 80 <= seen["wsi"] <= 160 and 80 <= seen["rna"] <= 160
    with pytest.raises(ValueError):
        build_model("survpath_ext", sizes, 15, 4, 16, mod_drop_p=0.6)
    with pytest.raises(ValueError):
        forward(build_model("survpath", sizes, 15, 4, 16), "survpath", batch, "cpu", drop="wsi")


def test_slide_augmentations():
    from survext.augment.wsi import augment_bag, select_slides
    feats = torch.cat([torch.randn(300, 8) + 5, torch.zeros(100, 8)])  # 100 rows of padding
    assert augment_bag(feats) is feats                                    # off: untouched
    torch.manual_seed(0)
    m = augment_bag(feats, patch_mask_p=0.25)
    zero_real = (m[:300].abs().sum(1) == 0).float().mean().item()
    assert 0.15 < zero_real < 0.35 and (m[300:] == 0).all()
    n = augment_bag(feats, feat_noise_std=0.1)
    assert not torch.equal(n[:300], feats[:300]) and (n[300:] == 0).all()
    assert torch.allclose(n[:300], feats[:300], atol=1.0)
    rng = np.random.default_rng(0)
    assert select_slides(["a"], 0.9, rng) == ["a"]
    np.random.seed(0)
    for r in (rng, None):  # Generator and the legacy np.random used by the dataset workers
        for _ in range(50):
            kept = select_slides(["a", "b", "c"], 0.9, r)
            assert 1 <= len(kept) <= 3 and set(kept) <= {"a", "b", "c"}


def test_rna_augmentations():
    from survext.augment.rna import augment_genes, mask_pathways
    x = torch.rand(1000) + 0.5
    assert augment_genes(x) is x
    torch.manual_seed(0)
    d = augment_genes(x, gene_dropout_p=0.1)
    assert 0.05 < (d == 0).float().mean().item() < 0.15
    nz = augment_genes(x, rna_noise_std=0.05)
    assert 0.03 < (nz - x).std().item() < 0.07
    paths = [torch.ones(4) for _ in range(200)]
    masked = mask_pathways(paths, 0.1)
    n_zero = sum(bool((p == 0).all()) for p in masked)
    assert 5 <= n_zero <= 40 and mask_pathways(paths, 0.0) is paths


def test_mixup_keeps_label_class_and_test_untouched(synth):
    from survext.augment.mixup import draw_lambda, mix_bags
    assert all(0.5 <= draw_lambda(0.4) <= 1.0 for _ in range(100))
    a, b = torch.zeros(10, 3), torch.ones(10, 3)
    assert mix_bags(a, b, 0.7).sum().item() == 3 * 3      # 7 rows from a, 3 from b
    coh = _cohort(synth)
    tr, te = load_split(synth["paths"]["split_dir"], 0, "/")
    fd = FoldData(coh, tr, te)
    aug = {"mixup_p": 1.0, "gene_dropout_p": 0.5, "patch_mask_p": 0.5}
    ds = SurvDataset(fd, fd.train_ids, None, train=True, n_patches=30, feature_cache=synth["cache"], aug=aug)
    np.random.seed(0); torch.manual_seed(0)
    for i in range(10):
        it = ds[i]
        assert int(it["bin"]) == ds.bin[i] and float(it["censor"]) == ds.censor[i] and it["wsi"].shape == (30, 4 * 4)
        assert not torch.equal(it["rna"], ds.rna[i])                       # mixed with a partner
    te_ds = SurvDataset(fd, fd.test_ids, None, train=False, feature_cache=synth["cache"], aug=aug)
    assert te_ds.aug == {} and torch.equal(te_ds[0]["rna"], te_ds.rna[0])  # test patients never augmented


def test_train_frac_same_subset_for_every_run(synth):
    from survext.train.train_survival import subsample_train
    pts = _cohort(synth).patients
    tr, _ = load_split(synth["paths"]["split_dir"], 0, "/")
    a = subsample_train(pts, tr, 0.5, fold=0)
    assert a == subsample_train(pts, tr, 0.5, fold=0)            # deterministic per fold
    assert a != subsample_train(pts, tr, 0.5, fold=1)
    for e in (0.0, 1.0):                                         # stratified by death
        n_all = int((pts.loc[tr, "event"] == e).sum())
        assert abs(int((pts.loc[a, "event"] == e).sum()) - round(0.5 * n_all)) <= 1


def test_infonce_pretraining_end_to_end(synth, tmp_path, monkeypatch):
    import survext.train.train_survival as T
    monkeypatch.setattr(T, "default_paths", lambda cohort, ps="hallmarks": dict(synth["paths"]))
    os.makedirs(tmp_path / "pooled")
    pooled = pd.DataFrame([[c] + synth["cache"][c].mean(0).tolist() for c in synth["cids"]],
                          columns=["case_id"] + [f"f{i}" for i in range(16)])
    pooled.to_csv(tmp_path / "pooled" / "uni_luad.csv.gz", index=False)
    monkeypatch.setenv("POOLED_ROOT", str(tmp_path))
    cfg = load_config(None, ["model=survpath", "pretrain=infonce", "pretrain_pool=cohort", "pretrain_epochs=30",
                             "pretrain_batch=16", "train_frac=0.5", "epochs=1", "n_patches=32", "wsi_dim=16",
                             "config_id=T_e3"])
    rec = run(cfg, "luad", 0, 1, None, str(tmp_path / "res"), root="/", feature_cache=synth["cache"],
              device=torch.device("cpu"))
    assert rec["pretrain_n"] == 40 and rec["n_train"] == 20       # pretraining sees every training patient
    assert rec["pretrain_loss_last"] < rec["pretrain_loss_first"] and rec["pretrain_top1"] > rec["pretrain_chance"]
    with pytest.raises(ValueError):
        run(load_config(None, ["model=snn", "pretrain=simclr", "epochs=1"]), "luad", 0, 1, None,
            str(tmp_path / "bad"), root="/", device=torch.device("cpu"))


def test_single_branch():
    from survext.models.factory import build_model, forward
    sizes = [5, 7, 3]
    rna_only = build_model("survpath_ext", sizes, 15, 4, 16, single_branch="rna").eval()
    wsi_only = build_model("survpath_ext", sizes, 15, 4, 16, single_branch="wsi").eval()
    batch = _ext_batch(sizes)
    other_wsi = dict(batch, wsi=torch.randn(1, 9, 16))
    other_rna = dict(batch, pathways=[torch.rand(g) for g in sizes])
    assert torch.allclose(forward(rna_only, "survpath_ext", batch, "cpu"), forward(rna_only, "survpath_ext", other_wsi, "cpu"))
    assert torch.allclose(forward(wsi_only, "survpath_ext", batch, "cpu"), forward(wsi_only, "survpath_ext", other_rna, "cpu"))
    with pytest.raises(ValueError):
        build_model("survpath_ext", sizes, 15, 4, 16, single_branch="clinical")


def test_external_all_patients_fit_and_scoring(synth, tmp_path, monkeypatch):
    import survext.train.train_survival as T
    from survext.data.cohort import Cohort
    from survext.data.dataset import make_loader
    from survext.eval.external import ExternalFold
    monkeypatch.setattr(T, "default_paths", lambda cohort, ps="hallmarks": dict(synth["paths"]))
    cfg = load_config(None, ["model=snn", "epochs=1", "config_id=T_ext"])
    rec = run(cfg, "luad", -1, 1, None, str(tmp_path), root="/", device=torch.device("cpu"))
    d = tmp_path / "external" / "survext" / "T_ext" / "luad" / "seed1" / "foldall"
    assert rec["fold"] == "all" and rec["n_train"] == 60 and (d / "model.pt").exists()
    state = torch.load(d / "fold_state.pt", weights_only=False)
    coh = _cohort(synth)
    # an "external" cohort: same patients relabelled, scaled with the saved TCGA scaler
    ext = Cohort("ext", coh.patients.assign(site="CPTAC"), coh.rna, coh.pathway_names, coh.pathway_genes, coh.slides)
    fold = ExternalFold(ext, state)
    assert np.allclose(fold.rna_scaled.values, state["scaler"].transform(coh.rna).values)
    ds = SurvDataset(fold, list(ext.patients.index), None, train=False, need_wsi=False)
    from survext.models.factory import build_model
    m = build_model("snn", coh.omic_sizes, coh.rna.shape[1], 4, 16)
    m.load_state_dict(torch.load(d / "model.pt"))
    ids, logits = T.predict(m, "snn", make_loader(ds, False, 0), torch.device("cpu"))
    assert ids == list(ext.patients.index) and logits.shape == (60, 4)


def test_attention_heads_and_blocks():
    from survext.models.factory import build_model, forward
    sizes = [5, 7, 3]
    torch.manual_seed(3); r0 = build_model("survpath_ext", sizes, 15, 4, 16)
    assert len(r0.extra_blocks) == 0 and r0.cross_attender.attn.heads == 1   # defaults = R0
    for kw in ({"attn_heads": 2}, {"attn_blocks": 2}, {"attn_heads": 2, "attn_blocks": 2}, {"clin_mode": "tokens", "attn_blocks": 2}):
        m = build_model("survpath_ext", sizes, 15, 4, 16, **kw).eval()
        out = forward(m, "survpath_ext", _ext_batch(sizes), "cpu")
        assert out.shape == (1, 4) and torch.isfinite(out).all()
    assert build_model("survpath_ext", sizes, 15, 4, 16, attn_heads=2).cross_attender.attn.heads == 2
    with pytest.raises(ValueError):
        build_model("survpath_ext", sizes, 15, 4, 16, attn_heads=3)


def test_weighted_cindex_matches_sksurv_on_resamples():
    from survext.analysis.paired_bootstrap import pair_matrices, weighted_cindex
    rng = np.random.default_rng(0)
    n = 60
    t = rng.integers(1, 20, n).astype(float)            # many tied times
    e = (rng.random(n) < 0.6).astype(float)
    r = np.round(rng.normal(size=n), 1)                  # some tied risks
    P, C = pair_matrices(t, e, r)
    assert np.isclose(weighted_cindex(P, C, np.ones((1, n)))[0], harrell_cindex(t, e, r))
    for _ in range(5):                                   # an explicit resample = the weighted formula
        idx = rng.integers(0, n, n)
        w = np.bincount(idx, minlength=n)[None, :].astype(float)
        assert np.isclose(weighted_cindex(P, C, w)[0], harrell_cindex(t[idx], e[idx], r[idx]))


def test_cox_loss_matches_hand_computation():
    from survext.train.train_survival import cox_loss
    t = torch.tensor([5.0, 3.0, 8.0, 1.0]); e = torch.tensor([1.0, 0.0, 1.0, 1.0]); r = torch.tensor([0.2, -0.1, -0.5, 0.9])
    # Breslow: for each event i, r_i - log sum_{t_j >= t_i} exp(r_j); averaged over events
    want = 0.0
    for i in range(4):
        if e[i]:
            want += r[i] - torch.log(torch.exp(r[t >= t[i]]).sum())
    assert torch.isclose(cox_loss(r, t, e), -want / 3)
    assert cox_loss(r, t, torch.zeros(4)) is None


def test_cox_training_end_to_end(synth, tmp_path, monkeypatch):
    import survext.train.train_survival as T
    monkeypatch.setattr(T, "default_paths", lambda cohort, ps="hallmarks": dict(synth["paths"]))
    cfg = load_config(None, ["model=survpath", "loss=cox", "cox_batch=16", "epochs=2", "n_patches=32",
                             "pad_to_n_patches=false", "wsi_dim=16", "config_id=T_cox"])
    rec = run(cfg, "luad", 0, 1, None, str(tmp_path), root="/", feature_cache=synth["cache"], device=torch.device("cpu"))
    assert 0 <= rec["cindex"] <= 1
    with pytest.raises(ValueError):
        run(load_config(None, ["model=snn", "loss=mse", "epochs=1"]), "luad", 0, 1, None, str(tmp_path / "x"),
            root="/", device=torch.device("cpu"))


def test_clin_vars_and_shuffle(synth):
    from survext.models.survpath_ext import ClinicalEncoder
    enc = ClinicalEncoder(8, ["stage", "grade"])
    assert enc.forward([{"age": 50.0, "stage": 1.0, "grade": 2.0}], "cpu").shape == (1, 2, 8)
    with pytest.raises(ValueError):
        ClinicalEncoder(8, ["bmi"])
    coh = _cohort(synth)
    tr, te = load_split(synth["paths"]["split_dir"], 0, "/")
    fd = FoldData(coh, tr, te)
    a = SurvDataset(fd, fd.train_ids, None, train=True, need_wsi=False)
    b = SurvDataset(fd, fd.train_ids, None, train=True, need_wsi=False, clin_shuffle_seed=1)
    assert sorted(a.clin["age"].tolist()) == sorted(b.clin["age"].tolist())   # same values ...
    assert not a.clin["age"].equals(b.clin["age"])                            # ... other patients


def test_batch_skips_finished_and_survives_failures(synth, tmp_path, monkeypatch):
    import survext.train.run_batch as B
    import survext.train.train_survival as T
    monkeypatch.setattr(T, "default_paths", lambda cohort, ps="hallmarks": dict(synth["paths"]))
    cfg = tmp_path / "snn.yaml"
    cfg.write_text("config_id: T_snn\nmodel: snn\n")
    res = tmp_path / "res"
    kw = dict(root="/", device=torch.device("cpu"))
    assert len(B.run_all([str(cfg)], "luad", [1], [0, 1], ["epochs=1"], None, str(res), **kw)["done"]) == 2
    # finished runs are skipped; fold 7 has no split file, fails, and does not stop fold 2
    out = B.run_all([str(cfg)], "luad", [1], [0, 7, 2], ["epochs=1"], None, str(res), **kw)
    assert len(out["skipped"]) == 1 and len(out["failed"]) == 1 and len(out["done"]) == 1
    # a different config never reuses an old result
    out = B.run_all([str(cfg)], "luad", [1], [0], ["epochs=2"], None, str(res), **kw)
    assert len(out["failed"]) == 1 and not out["skipped"]


def test_paired_compare():
    rows = []
    for f in range(5):
        for s in (1, 2, 3):
            rows.append({"config_id": "R0", "cohort": "luad", "fold": f, "seed": s, "cindex": 0.55})
            rows.append({"config_id": "X", "cohort": "luad", "fold": f, "seed": s, "cindex": 0.57 + 0.001 * f})
    out = paired_compare(pd.DataFrame(rows), "R0", "X", "luad")
    assert out["pairs"] == 15 and out["delta_mean"] > 0 and out["wilcoxon_p"] < 0.05


# ---------------------------------------------------------------- real repo files (skip if absent)
@pytest.mark.skipif(not os.path.exists(os.path.join(REPO, "datasets_csv/raw_rna_data/hallmarks/luad/rna_clean.csv")),
                    reason="LUAD RNA not in this checkout")
def test_real_luad_files():
    coh = load_cohort("luad", REPO)
    # 461 in the cohort, 9 without slide features (tcga_luad_available.csv) -> 452, as in our main.py runs
    assert len(coh.patients) == 452 and len(coh.pathway_genes) == 50
    assert sum(coh.omic_sizes) == 7110 and coh.rna.shape[1] == 4241
    for k in range(5):
        tr, te = load_split("splits/5foldcv/tcga_luad", k, REPO)
        fd = FoldData(coh, tr, te)
        assert set(fd.train_ids).isdisjoint(fd.test_ids)
        assert set(coh.patients.loc[fd.train_ids, "site"]).isdisjoint(coh.patients.loc[fd.test_ids, "site"])
