<!-- provenance: authored 2026-10-24 from earlier analysis code by the same author (not distributed).
     Measured on a cluster transfer node against ftp.cngb.org (MOSTA, CNGB STDS0000058). -->

# Downloading large public datasets to a cluster

What to do when the inputs are multi-GB public files (MOSTA Stereo-seq GEMs and h5ads on CNGB,
10x Xenium/Visium bundles, GEO supplements). Every rule here cost a real night.

## 1. Measure the throttle before choosing a tool

CNGB throttles **per connection**: a single `wget` stream held ~6 MB/min, while 8 byte-range
connections on the same file reached 54 MB/min (10-23, on the transfer node). A 4 GB file takes 11 h on one
stream and about 75 min on eight. Before a batch, test one file for 4 minutes both ways and
check that ranges really work: `curl -sL -r 0-1023 -o /dev/null -D - <url>` must answer `206` with a
`Content-Range: bytes 0-1023/<size>` header (`Accept-Ranges` is optional, so its absence proves
nothing). If the server does not
throttle per connection, a plain `wget -c` is simpler and enough.

## 2. A segmented downloader must check what the server returned

A byte-range downloader writes N parts and concatenates them. Two server answers will silently
corrupt a part if the script just appends whatever arrives:

- **A retry that restarts the range.** `curl --retry 3 -r A-B URL >> part` re-sends the range
  from A on every retry, so the bytes already appended are written again and the part comes out
  larger than its range. This is the most likely cause of the 4 over-filled files on 10-23/24
  (inferred from the code and the symptom, not replayed).
- **A 200 instead of a 206.** A server or proxy that ignores `Range` sends the whole file with
  status 200; appended to a part, that part holds the start of the file.

The pattern that holds up:

1. Each attempt writes its own file: `curl -sL -r $((a+have))-$b -o part.cur -w '%{http_code}'`.
   No `--retry`; the loop is the retry. `-L` follows redirects (CDN-backed hosts); `%{http_code}`
   is then the final response's status, which is the one to check.
2. Append only when the status is **206**, and only up to the bytes still missing:
   `head -c $((want - have)) part.cur >> part`. A 206 that was cut off still keeps its prefix.
3. A part larger than its range is a **failure**, never something to truncate: an over-filled
   part can hold wrong bytes before the cut point. Move the `.parts` dir aside and restart it.
4. Check the concatenated size against `Content-Length`, then the format (`gzip -t` for `.gz`;
   for an h5ad, size is all a downloader can check, so open it in the first job that reads it).
5. Write `OUT` with an atomic `mv` and only then a `OUT.DONE` marker. Downstream steps start on
   `.DONE`, never on the file existing.

Even when the size matches, parts from a run with the old append bug are not trustworthy.
Restart them clean instead of reusing them.

## 3. One writer per file

Never let two downloaders (a `wget` loop and a segmented queue, or two sessions) work on the
same output. Take a per-file `flock` in every downloader. On 10-23 a slow `wget` loop was kept
running beside the segmented queues on the strength of an "instruction not to kill them" that
traced back to an agent's brief, not to the user. Check where a constraint came from before
working around it. If one tool is clearly better (§1), stop the other one: kill its tmux
session, then look for orphaned `wget`/`curl` processes (they survive their tmux session as
PPID 1) and kill only your own that write the stopped file: `pgrep -u "$USER" -af 'wget.*<file>'`,
check each command line, then `kill <pid>`. A transfer node is shared; a bare `pgrep wget` lists
other users' downloads too.

## 4. Where and how to run it

- Download on the **transfer node**, in a detached `tmux` session per file or per
  queue, logging to a file next to the data. Never on a login node and never in a SLURM job.
- Keep each file's raw download in one directory with its `.DONE` marker. Raw public inputs are
  re-downloadable, so they are **not** backed up to standby (back up the outputs you derive).
- Scratch purges by access time: a download that sits unused for a month is gone. Start the
  pipeline on each file as its `.DONE` lands, with a watcher, rather than in one batch at the end.

## 5. Checklist before an unattended night

- [ ] Throttle measured (§1); tool chosen and its reason written down.
- [ ] Downloader checks the 206 status, caps each part and fails an over-filled one (§2).
- [ ] One writer per file; no leftover loops or orphan processes (§3).
- [ ] Watcher or queue starts processing on `.DONE`.
- [ ] Failed files are listed in the morning report with their state (`.parts` present, no
      `.DONE`), not left as "downloading".
