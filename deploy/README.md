# Putting DEGexplorer on the web

The app runs the same way on a server. In hosted mode it cannot read folders on the
server, limits the size of uploads, and tells visitors how their files are handled.

| Setting (environment variable) | Meaning |
|---|---|
| `DEGEXPLORER_HOSTED=true` | hosted mode; set this on every public server |
| `DEGEXPLORER_MAX_UPLOAD_MB=300` | largest file a visitor can upload |
| `DEGEXPLORER_KEGG=true` | turns KEGG on; see below |

KEGG is off on a public server. [KEGG](https://www.kegg.jp/kegg/legal.html) lets academic
users query it for their own work, but asks anyone who offers a service with it for a
licence. If you have that licence, switch it on with the last setting. Visitors can still
use Reactome, WikiPathways and GO, and the app has KEGG when they run it on their own
computer.

There are two ways to run it.

- Posit Connect Cloud publishes straight from a GitHub repository. It installs the
  packages in `renv.lock`, and it knows R only up to 4.6.0, so the branch it publishes from
  needs its own list. The branch `connect-cloud` is `main` plus two files: `renv.lock`
  written by `deploy/connect_cloud.R`, and an empty file `HOSTED` that switches hosted mode
  on. In Connect Cloud choose Publish > From GitHub > Shiny, then this repository, the
  branch `connect-cloud` and `app.R`.
- On your own server, use the `Dockerfile` in the repository. It installs everything
  and serves the app on port 7860.

The [online version](https://kaisarimam-degexplorer.share.connect.posit.cloud) runs on Connect Cloud's free plan since December 2026. Three
things we learned:

- Set the memory to 4 GB (Settings > Compute). With the default 2 GB the server runs out of
  memory while it compiles EBSeq.
- Every republish compiles the Bioconductor packages again, which takes about 15 minutes, and
  the app is offline meanwhile. Collect changes before you push to `connect-cloud`.
- Set at most two worker processes (Settings > Runtime), because each one can need 1 to 2 GB.

The `Dockerfile` has not been tested yet. If you try it, please report how it went.

One R process serves its visitors one after the other: while an analysis runs, others on
the same process wait. Allow about 2 GB of memory per process for a human gene matrix
with GO annotation, and more for transcripts.
