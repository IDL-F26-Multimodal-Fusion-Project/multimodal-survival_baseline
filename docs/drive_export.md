# Getting the export folder to Google Drive

Two ways to move `$SCRATCH/idl_exports/v1/` (not in git -- see its own README.md for
what's inside) to a Google Drive that Goodness and Peter can reach. Neither was
configured or logged into as part of this check -- both are written so you (Samuel or
Simbiat) can run them yourselves.

**Folder size:** run `du -sh $SCRATCH/idl_exports/v1/` for the current number -- see
`docs/patient_join.md` for the size at the time of this check.

## Route (a): rclone

`rclone` is already on `PATH` on Narval (`rclone v1.62.2-DEV`, confirmed with `rclone
version` -- no module to load, it's a system binary, not an Alliance-provided module).
Narval's login node has no browser, so `rclone config` can't complete the normal OAuth
flow there directly. The standard two-machine pattern:

1. **On your laptop** (with `rclone` installed and a browser): run
   ```bash
   rclone authorize "drive"
   ```
   This opens a browser tab, asks you to sign in to the Google account that owns (or
   has edit access to) the target Drive folder, and then prints a block of JSON config
   token to your terminal -- copy it.

2. **On Narval**: run
   ```bash
   rclone config
   ```
   Choose `n` (new remote), name it (e.g. `gdrive`), pick `drive` as the storage type,
   leave client_id/client_secret blank (use rclone's own), choose scope `drive` (full
   access) or `drive.file` (only files rclone creates -- safer, pick this unless you
   need to browse existing files), and when asked "Use auto config?" answer **no**
   (`N`) -- this is what lets you paste the token from step 1 instead of trying to open
   a browser on the login node itself.

3. **Copy the folder**:
   ```bash
   rclone copy "$SCRATCH/idl_exports/v1" gdrive:idl_exports/v1 --progress
   ```

4. Share the resulting Drive folder with Goodness and Peter's Google accounts (from
   Drive's own sharing UI, not rclone).

## Route (b): scp to a laptop, then drag into Drive

Simpler, no OAuth, no rclone config, but it round-trips through your own machine and
its disk needs to hold the folder temporarily.

1. **From your laptop** (not Narval -- initiate the transfer from the machine you're
   downloading *to*):
   ```bash
   scp -r <narval-username>@narval.alliancecan.ca:$SCRATCH/idl_exports/v1 ./idl_exports_v1
   ```
   (Replace `$SCRATCH` with its expanded value, e.g. `/scratch/<narval-username>`,
   since `scp` won't expand a remote environment variable for you -- run `echo
   $SCRATCH` on Narval first if you're not sure what yours is.)
2. Open Google Drive in a browser, create the target folder, and drag
   `idl_exports_v1/` into it (or use Drive for Desktop if installed, which syncs a
   local folder automatically).
3. Share the folder with Goodness and Peter.

## Which to use

Route (a) is better if this export folder will be updated again later (v2, v3, ...) --
`rclone copy` only transfers what changed. Route (b) is simpler for a one-off and needs
no setup, at the cost of a manual re-upload next time.
