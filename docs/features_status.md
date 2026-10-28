# Feature extraction verification

## COADREAD / ctranspath
_Checked 2026-10-23 20:31 UTC, features under `/scratch/sadeniji/idl_shared/features/ctranspath/pt_files`._

- Expected slides (from `datasets_csv/metadata/tcga_coadread.csv`): 301
- Present, valid `.pt` files (`[N, 768]` float, no NaN/Inf): 301
- Missing (no `.pt` file yet): 0
- Present but invalid (wrong shape/dtype/NaN/Inf): 0

**Log scan** (`/home/sadeniji/idlf26_project/repro/slurm_logs/coadread-ctranspath_*.out`):
- `skipped` lines: 0
- `ERROR` lines: 0


## STAD / ctranspath
_Checked 2026-10-23 18:44 UTC, features under `/scratch/sadeniji/idl_shared/features/ctranspath/pt_files`._

- Expected slides (from `datasets_csv/metadata/tcga_stad.csv`): 343
- Present, valid `.pt` files (`[N, 768]` float, no NaN/Inf): 343
- Missing (no `.pt` file yet): 0
- Present but invalid (wrong shape/dtype/NaN/Inf): 0

**Log scan** (`/home/sadeniji/idlf26_project/repro/slurm_logs/stad-ctranspath_*.out`):
- `skipped` lines: 0
- `ERROR` lines: 0


## HNSC / ctranspath
_Checked 2026-10-23 18:13 UTC, features under `/scratch/sadeniji/idl_shared/features/ctranspath/pt_files`._

- Expected slides (from `datasets_csv/metadata/tcga_hnsc.csv`): 414
- Present, valid `.pt` files (`[N, 768]` float, no NaN/Inf): 414
- Missing (no `.pt` file yet): 0
- Present but invalid (wrong shape/dtype/NaN/Inf): 0

**Log scan** (`/home/sadeniji/idlf26_project/repro/slurm_logs/hnsc-ctranspath_*.out`):
- `skipped` lines: 0
- `ERROR` lines: 0


## COADREAD / ctranspath
_Checked 2026-10-23 18:13 UTC, features under `/scratch/sadeniji/idl_shared/features/ctranspath/pt_files`._

- Expected slides (from `datasets_csv/metadata/tcga_coadread.csv`): 301
- Present, valid `.pt` files (`[N, 768]` float, no NaN/Inf): 300
- Missing (no `.pt` file yet): 1
- Present but invalid (wrong shape/dtype/NaN/Inf): 0

**Missing slide_ids** (1):
- TCGA-F5-6861-01Z-00-DX1.011b771b-f52e-412e-9352-1578349beaf1

**Log scan** (`/home/sadeniji/idlf26_project/repro/slurm_logs/coadread-ctranspath_*.out`):
- `skipped` lines: 0
- `ERROR` lines: 0


## BRCA / ctranspath
_Checked 2026-10-23 18:07 UTC, features under `/scratch/sadeniji/idl_shared/features/ctranspath/pt_files`._

- Expected slides (from `datasets_csv/metadata/tcga_brca.csv`): 931
- Present, valid `.pt` files (`[N, 768]` float, no NaN/Inf): 931
- Missing (no `.pt` file yet): 0
- Present but invalid (wrong shape/dtype/NaN/Inf): 0

**Log scan** (`/home/sadeniji/idlf26_project/repro/slurm_logs/brca-ctranspath_*.out`):
- `skipped` lines: 0
- `ERROR` lines: 0


## BLCA / ctranspath
_Checked 2026-10-23 18:04 UTC, features under `/scratch/sadeniji/idl_shared/features/ctranspath/pt_files`._

- Expected slides (from `datasets_csv/metadata/tcga_blca.csv`): 423
- Present, valid `.pt` files (`[N, 768]` float, no NaN/Inf): 423
- Missing (no `.pt` file yet): 0
- Present but invalid (wrong shape/dtype/NaN/Inf): 0

**Log scan** (`/home/sadeniji/idlf26_project/repro/slurm_logs/blca-ctranspath_*.out`):
- `skipped` lines: 0
- `ERROR` lines: 0


## UCEC / uni
_Checked 2026-10-22 16:41 UTC, features under `/scratch/sadeniji/idl_shared/features/uni/pt_files`._

- Expected slides (from `datasets_csv/metadata/tcga_ucec.csv`): 561
- Present, valid `.pt` files (`[N, 1024]` float, no NaN/Inf): 561
- Missing (no `.pt` file yet): 0
- Present but invalid (wrong shape/dtype/NaN/Inf): 0

**Log scan** (`/home/sadeniji/idlf26_project/multimodal-survival_baseline/slurm_logs/ucec-uni_*.out`):
- `skipped` lines: 0
- `ERROR` lines: 0


## KIRC / uni
_Checked 2026-10-22 16:40 UTC, features under `/scratch/sadeniji/idl_shared/features/uni/pt_files`._

- Expected slides (from `datasets_csv/metadata/tcga_kirc.csv`): 513
- Present, valid `.pt` files (`[N, 1024]` float, no NaN/Inf): 513
- Missing (no `.pt` file yet): 0
- Present but invalid (wrong shape/dtype/NaN/Inf): 0

**Log scan** (`/home/sadeniji/idlf26_project/multimodal-survival_baseline/slurm_logs/kirc-uni_*.out`):
- `skipped` lines: 0
- `ERROR` lines: 0


## LUAD / uni
_Checked 2026-10-22 16:25 UTC, features under `/scratch/sadeniji/idl_shared/features/uni/pt_files`._

- Expected slides (from `datasets_csv/metadata/tcga_luad.csv`): 523
- Present, valid `.pt` files (`[N, 1024]` float, no NaN/Inf): 514
- Missing (no `.pt` file yet): 9
- Present but invalid (wrong shape/dtype/NaN/Inf): 0

**Missing slide_ids** (9):
- TCGA-05-4384-01Z-00-DX1.CA68BF29-BBE3-4C8E-B48B-554431A9EE13
- TCGA-05-4390-01Z-00-DX1.858E64DF-DD3E-4F43-B7C1-CE35B33F1C90
- TCGA-05-4425-01Z-00-DX1.82B093EE-49BC-4FD9-91AC-4CC89944309D
- TCGA-05-5420-01Z-00-DX1.8C253A99-44FD-48B6-AF31-D808CCB7DB1E
- TCGA-05-5423-01Z-00-DX1.CCCF5FDB-ACAD-4D9D-80DF-556F0D6284AF
- TCGA-05-5425-01Z-00-DX1.85865B2F-4888-43DD-A501-458BEFCF832B
- TCGA-05-5428-01Z-00-DX1.8018AD62-F1CE-4BFF-8EFD-3F2D4513FC11
- TCGA-05-5429-01Z-00-DX1.20729065-FADA-4E43-98D7-AFA5FB4A0447
- TCGA-05-5715-01Z-00-DX1.D3F0A1FA-2507-45FF-823F-F9981E62BB4C

**Log scan** (`/home/sadeniji/idlf26_project/multimodal-survival_baseline/slurm_logs/luad-uni_*.out`):
- `skipped` lines: 0
- `ERROR` lines: 10
  - luad-uni_6779278_0.out: [4/31] TCGA-05-5715-01Z-00-DX1.D3F0A1FA-2507-45FF-823F-F9981E62BB4C.svs ERROR ValueError: pixel size unknown
  - luad-uni_6779278_1.out: [13/30] TCGA-05-4425-01Z-00-DX1.82B093EE-49BC-4FD9-91AC-4CC89944309D.svs ERROR ValueError: pixel size unknown
  - luad-uni_6779278_12.out: [20/30] TCGA-05-4384-01Z-00-DX1.CA68BF29-BBE3-4C8E-B48B-554431A9EE13.svs ERROR ValueError: pixel size unknown
  - luad-uni_6779278_16.out: [25/30] TCGA-05-4410-01Z-00-DX1.E5B66334-4949-4F45-9200-296B1A2F1AD5.svs ERROR ValueError: pixel size unknown
  - luad-uni_6779278_17.out: [9/30] TCGA-05-5425-01Z-00-DX1.85865B2F-4888-43DD-A501-458BEFCF832B.svs ERROR ValueError: pixel size unknown
  - luad-uni_6779278_17.out: [11/30] TCGA-05-5423-01Z-00-DX1.CCCF5FDB-ACAD-4D9D-80DF-556F0D6284AF.svs ERROR ValueError: pixel size unknown
  - luad-uni_6779278_2.out: [2/30] TCGA-05-5429-01Z-00-DX1.20729065-FADA-4E43-98D7-AFA5FB4A0447.svs ERROR ValueError: pixel size unknown
  - luad-uni_6779278_7.out: [14/30] TCGA-05-5420-01Z-00-DX1.8C253A99-44FD-48B6-AF31-D808CCB7DB1E.svs ERROR ValueError: pixel size unknown
  - luad-uni_6779278_8.out: [30/30] TCGA-05-4390-01Z-00-DX1.858E64DF-DD3E-4F43-B7C1-CE35B33F1C90.svs ERROR ValueError: pixel size unknown
  - luad-uni_6779278_9.out: [6/30] TCGA-05-5428-01Z-00-DX1.8018AD62-F1CE-4BFF-8EFD-3F2D4513FC11.svs ERROR ValueError: pixel size unknown


## LUAD / resnet50
_Checked 2026-10-22 16:12 UTC, features under `/scratch/sadeniji/idl_shared/features/resnet50/pt_files`._

- Expected slides (from `datasets_csv/metadata/tcga_luad.csv`): 523
- Present, valid `.pt` files (`[N, 1024]` float, no NaN/Inf): 514
- Missing (no `.pt` file yet): 9
- Present but invalid (wrong shape/dtype/NaN/Inf): 0

**Missing slide_ids** (9):
- TCGA-05-4384-01Z-00-DX1.CA68BF29-BBE3-4C8E-B48B-554431A9EE13
- TCGA-05-4390-01Z-00-DX1.858E64DF-DD3E-4F43-B7C1-CE35B33F1C90
- TCGA-05-4425-01Z-00-DX1.82B093EE-49BC-4FD9-91AC-4CC89944309D
- TCGA-05-5420-01Z-00-DX1.8C253A99-44FD-48B6-AF31-D808CCB7DB1E
- TCGA-05-5423-01Z-00-DX1.CCCF5FDB-ACAD-4D9D-80DF-556F0D6284AF
- TCGA-05-5425-01Z-00-DX1.85865B2F-4888-43DD-A501-458BEFCF832B
- TCGA-05-5428-01Z-00-DX1.8018AD62-F1CE-4BFF-8EFD-3F2D4513FC11
- TCGA-05-5429-01Z-00-DX1.20729065-FADA-4E43-98D7-AFA5FB4A0447
- TCGA-05-5715-01Z-00-DX1.D3F0A1FA-2507-45FF-823F-F9981E62BB4C

**Log scan** (`/home/sadeniji/idlf26_project/multimodal-survival_baseline/slurm_logs/luad-resnet50_*.out`):
- `skipped` lines: 0
- `ERROR` lines: 10
  - luad-resnet50_6779315_0.out: [7/61] TCGA-05-5715-01Z-00-DX1.D3F0A1FA-2507-45FF-823F-F9981E62BB4C.svs ERROR ValueError: pixel size unknown
  - luad-resnet50_6779315_0.out: [12/61] TCGA-05-5428-01Z-00-DX1.8018AD62-F1CE-4BFF-8EFD-3F2D4513FC11.svs ERROR ValueError: pixel size unknown
  - luad-resnet50_6779315_1.out: [25/60] TCGA-05-4425-01Z-00-DX1.82B093EE-49BC-4FD9-91AC-4CC89944309D.svs ERROR ValueError: pixel size unknown
  - luad-resnet50_6779315_2.out: [3/60] TCGA-05-5429-01Z-00-DX1.20729065-FADA-4E43-98D7-AFA5FB4A0447.svs ERROR ValueError: pixel size unknown
  - luad-resnet50_6779315_3.out: [40/60] TCGA-05-4384-01Z-00-DX1.CA68BF29-BBE3-4C8E-B48B-554431A9EE13.svs ERROR ValueError: pixel size unknown
  - luad-resnet50_6779315_7.out: [27/60] TCGA-05-5420-01Z-00-DX1.8C253A99-44FD-48B6-AF31-D808CCB7DB1E.svs ERROR ValueError: pixel size unknown
  - luad-resnet50_6779315_7.out: [50/60] TCGA-05-4410-01Z-00-DX1.E5B66334-4949-4F45-9200-296B1A2F1AD5.svs ERROR ValueError: pixel size unknown
  - luad-resnet50_6779315_8.out: [18/60] TCGA-05-5425-01Z-00-DX1.85865B2F-4888-43DD-A501-458BEFCF832B.svs ERROR ValueError: pixel size unknown
  - luad-resnet50_6779315_8.out: [22/60] TCGA-05-5423-01Z-00-DX1.CCCF5FDB-ACAD-4D9D-80DF-556F0D6284AF.svs ERROR ValueError: pixel size unknown
  - luad-resnet50_6779315_8.out: [59/60] TCGA-05-4390-01Z-00-DX1.858E64DF-DD3E-4F43-B7C1-CE35B33F1C90.svs ERROR ValueError: pixel size unknown


## LUAD / uni
_Checked 2026-10-22 14:55 UTC, features under `/scratch/sadeniji/idl_shared/features/uni/pt_files`._

- Expected slides (from `datasets_csv/metadata/tcga_luad.csv`): 523
- Present, valid `.pt` files (`[N, 1024]` float, no NaN/Inf): 4
- Missing (no `.pt` file yet): 519
- Present but invalid (wrong shape/dtype/NaN/Inf): 0

**Missing slide_ids** (519):
- TCGA-05-4245-01Z-00-DX1.36ff5403-d4bb-4415-b2c5-7c750d655cde
- TCGA-05-4249-01Z-00-DX1.9fce0297-cc19-4c04-872c-4466ee4024db
- TCGA-05-4250-01Z-00-DX1.90f67fdf-dff9-46ca-af71-0978d7c221ba
- TCGA-05-4382-01Z-00-DX1.76b49a4c-dbbb-48b0-b677-6d3037e5ce88
- TCGA-05-4384-01Z-00-DX1.CA68BF29-BBE3-4C8E-B48B-554431A9EE13
- TCGA-05-4390-01Z-00-DX1.858E64DF-DD3E-4F43-B7C1-CE35B33F1C90
- TCGA-05-4396-01Z-00-DX1.49DD5F68-7473-4945-B384-EA6D5AE383CB
- TCGA-05-4397-01Z-00-DX1.00e9cdb3-b50e-439c-86b0-d7b73b802c0d
- TCGA-05-4398-01Z-00-DX1.269bc75f-492e-48b1-87ee-85924aa80e74
- TCGA-05-4402-01Z-00-DX1.c653ddc2-88c1-45ac-88e7-4e512b8e8d53
- TCGA-05-4403-01Z-00-DX1.fee8e988-956c-42a2-a6c5-06b6d6736295
- TCGA-05-4405-01Z-00-DX1.D57EC2B2-3A59-4954-86A7-61782938BCC5
- TCGA-05-4415-01Z-00-DX1.55E0C429-B308-4962-8DA9-41D7D3F7764E
- TCGA-05-4417-01Z-00-DX1.6E534856-996F-4BD9-8AFC-7B1BF627E505
- TCGA-05-4418-01Z-00-DX1.f3863ea5-564f-482f-9878-cc104cf69401
- TCGA-05-4422-01Z-00-DX1.4802093f-71ea-43d5-bd92-b4bd7fc8c5bf
- TCGA-05-4424-01Z-00-DX1.4892016C-1A96-4A72-ACB8-FFD282FC4E69
- TCGA-05-4425-01Z-00-DX1.82B093EE-49BC-4FD9-91AC-4CC89944309D
- TCGA-05-4426-01Z-00-DX1.4c9da782-f4aa-4c4f-b3aa-fae2259f236f
- TCGA-05-4427-01Z-00-DX1.36CF4E93-3FBB-4346-A26B-85F0D9D0575D
- TCGA-05-4430-01Z-00-DX1.95659bbb-3091-4370-bc1d-6c6c1baa7b3d
- TCGA-05-4432-01Z-00-DX1.90d00d62-402b-404a-85e2-0edf869193ab
- TCGA-05-4433-01Z-00-DX1.5843D3CC-CB24-4A0A-BB65-78A5DAA11D84
- TCGA-05-4434-01Z-00-DX1.f3f5c89c-306f-4876-98fa-f7bd231f2e10
- TCGA-05-5420-01Z-00-DX1.8C253A99-44FD-48B6-AF31-D808CCB7DB1E
- TCGA-05-5423-01Z-00-DX1.CCCF5FDB-ACAD-4D9D-80DF-556F0D6284AF
- TCGA-05-5425-01Z-00-DX1.85865B2F-4888-43DD-A501-458BEFCF832B
- TCGA-05-5428-01Z-00-DX1.8018AD62-F1CE-4BFF-8EFD-3F2D4513FC11
- TCGA-05-5429-01Z-00-DX1.20729065-FADA-4E43-98D7-AFA5FB4A0447
- TCGA-05-5715-01Z-00-DX1.D3F0A1FA-2507-45FF-823F-F9981E62BB4C
- TCGA-35-3615-01Z-00-DX1.585128eb-6652-4b05-9a83-dc8f242904a6
- TCGA-35-4122-01Z-00-DX1.2ac022e4-e796-49e5-9a24-f0ff3f76a527
- TCGA-35-4123-01Z-00-DX1.990553a8-657e-49ec-9782-e6d30a4c4909
- TCGA-35-5375-01Z-00-DX1.10708170-750A-451B-BC10-0B4042540033
- TCGA-38-4625-01Z-00-DX1.ffdbfc1d-7a21-4e67-a54f-89597bd14a7f
- TCGA-38-4626-01Z-00-DX1.142bc018-bd79-4db9-84e2-f83a617ea92a
- TCGA-38-4627-01Z-00-DX1.fe406eb9-b38b-410d-aa1a-84ab8ac091c7
- TCGA-38-4628-01Z-00-DX1.eee4f100-142f-4d9c-8e38-b16aab123413
- TCGA-38-4629-01Z-00-DX1.d00cc280-5370-4b9f-9655-6c35deb94647
- TCGA-38-4630-01Z-00-DX1.d08d0193-c5ed-4db8-b236-1a4c3c3177b8
- TCGA-38-4631-01Z-00-DX1.5e0c873a-9c4c-4e0b-bf2e-e3cd8b760761
- TCGA-38-4632-01Z-00-DX1.5E05F85C-53BC-4280-8E7F-8B9DECEF849F
- TCGA-38-6178-01Z-00-DX1.5932337D-BA2B-455D-9E34-22961EFA2170
- TCGA-38-7271-01Z-00-DX1.EF258BEB-8DEA-483E-823A-1E0B90AAA392
- TCGA-38-A44F-01Z-00-DX1.B9958072-D8BB-40DD-B28E-2E83CE2B550B
- TCGA-44-2655-01Z-00-DX1.ee255271-780c-461c-ab23-5cd3504b5e4a
- TCGA-44-2656-01Z-00-DX1.5f247f31-4bb5-460d-a1f7-7dcdba33c835
- TCGA-44-2657-01Z-00-DX1.b7f608bd-2381-40a2-a757-ca4648a7de8a
- TCGA-44-2659-01Z-00-DX1.b33f40e6-bc18-48b0-8dad-bdb0a6a200b5
- TCGA-44-2661-01Z-00-DX1.20cfa0f8-e3ca-4c26-9dfe-b9d416cd94b1
- ... and 469 more

**Log scan** (`/home/sadeniji/idlf26_project/multimodal-survival_baseline/slurm_logs/luad-uni_*.out`):
- `skipped` lines: 0
- `ERROR` lines: 0


