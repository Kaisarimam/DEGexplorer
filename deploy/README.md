# Putting DEGexplorer on the web

The app runs the same way on a server. In hosted mode it cannot read folders on the
server, limits the size of uploads, and tells visitors how their files are handled.

| Setting (environment variable) | Meaning |
|---|---|
| `DEGEXPLORER_HOSTED=true` | hosted mode; set this on every public server |
| `DEGEXPLORER_MAX_UPLOAD_MB=300` | largest file a visitor can upload |

There are two ways to run it.

- Posit Connect Cloud publishes straight from a GitHub repository. Run
  `deploy/connect_cloud.R` first. It writes the list of packages the server needs.
  (shinyapps.io is being merged into this service.)
- On your own server, use the `Dockerfile` in the repository. It installs everything
  and serves the app on port 7860.

Neither route has been tested with version 1.1.0 yet. If you try one, please report how
it went.

One R process serves its visitors one after the other: while an analysis runs, others on
the same process wait. Allow about 2 GB of memory per process for a human gene matrix
with GO annotation, and more for transcripts.
