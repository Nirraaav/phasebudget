# Registration ledger

Each registered test was written as a design note in `docs/design/` and
committed before its test data were scored. This table gives, for each test
in the report, when its note was first committed and when its scoring output
was first committed.

The branch `registrations` of the public repository holds the full commit
history of the design notes, 125 commits from 10 September 2026, so a reader
can see each note as it stood when it was first committed and every later
change to it (amendments and result sections). It was cut from the private
development repository with `git filter-repo`, which:

- kept only the 62 design notes this repository published before M1;
- replaced the author's e-mail address with the GitHub noreply address;
- replaced the compute server's name, address and paths with placeholders
  (`<server checkout>`, `<lab NFS share>`, `<user>`).

No other text was changed, so each note's rules read in the branch exactly as
they were committed. The copies on `main` were later edited for wording only
(for example "the development notebook" in place of `WORKLOG.md`).

## What this does and does not show

Git commit times are set by the author's machine, and filtering rewrites
commit hashes, so the branch shows the order and content of the notes, not an
independent timestamp. GitHub's push times for the development repository
are in `benchmarks/results/runs/2026-10-01_github_push_events.tsv`, also from
the author's account. M1 (below) is the one test whose registration was
pushed to this public repository before its test data were read. GitHub
records each push to a public repository with its time, and anyone can list
them:

```bash
gh api repos/Nirraaav/phasebudget/activity --jq '.[] | [.timestamp, .activity_type, .after[0:7]] | @tsv'
```

The M1 registration commit `d8e0cef` was pushed at 2026-12-01 07:02:33 UTC
(12:32:33 IST); the test runs on the KCDH server started at 12:32:47 IST,
and the first test read was drawn after that. The test run logs name the
commit they ran.

To see a note as first committed:

```bash
git fetch origin registrations
git log --reverse --format='%h %cI %s' origin/registrations -- docs/design/<note>
git show <hash>:docs/design/<note>
```

## Ledger

| Test | Registration | First committed (branch `registrations`) | Scoring output | Output first committed |
|---|---|---|---|---|
| Test 1 | `docs/design/tool-run-ont-plan.md` | `098dca2`, 2026-10-01 19:48 | `benchmarks/results/runs/2026-10-02_tool_score_ont.txt` | 2026-10-02 12:07 |
| Test 2 | `docs/design/confidence-run-plan.md` | `62e6650`, 2026-10-02 21:09 | `benchmarks/results/runs/2026-10-03_confidence_test.txt` | 2026-10-04 13:26 |
| Test 3 | `docs/design/stratified-run-plan.md` | `6d9e235`, 2026-10-08 12:05 | `benchmarks/results/runs/2026-10-13_stratified_score.txt` | 2026-10-13 11:58 |
| Test 4 | `docs/design/third-test-plan.md` | `f725830`, 2026-10-13 12:50 | `benchmarks/results/runs/2026-10-14_third_score.txt` | 2026-10-15 00:28 |
| Test 5 | `docs/design/w1-ancestry-plan.md` | `d032542`, 2026-10-14 21:24 | `benchmarks/results/runs/2026-10-18_w1_score.txt` | 2026-10-18 23:48 |
| Test 6 | `docs/design/w1b-pooled-plan.md` | `3de4565`, 2026-10-15 02:02 | `benchmarks/results/runs/2026-10-18_w1b_score.txt` | 2026-10-19 00:51 |
| Test 7 | `docs/design/k1b-agreement-plan.md` | `4d816b5`, 2026-10-19 22:57 | `benchmarks/results/runs/2026-10-26_k1b_score.txt` | 2026-10-27 17:26 |
| Test 8 | `docs/design/k4b-clinical-agreement-plan.md` | `3ceccda`, 2026-10-27 17:43 | `benchmarks/results/runs/2026-10-27_k4b_score.txt` | 2026-10-27 18:47 |
| Test 9 | `docs/design/r3b-parent-labels-plan.md` | `3ceccda`, 2026-10-27 17:43 | `benchmarks/results/runs/2026-10-27_r3b_score.txt` | 2026-10-27 18:37 |
| Test 10 | `docs/design/k3b-hg005-plan.md` | `3ceccda`, 2026-10-27 17:43 | `benchmarks/results/runs/2026-10-27_k3b_hg005.txt` | 2026-10-29 11:24 |
| Test 11 | `docs/design/l8-hprc-key-selection.md` | `f76a95a`, 2026-11-24 12:19 | `benchmarks/results/runs/2026-11-24_l8_test.txt` | 2026-11-24 14:19 |
| Test 12 | `docs/design/l7-na12878-plan.md` | `99fd1b9`, 2026-11-22 20:15 | `benchmarks/results/runs/2026-11-24_l7_score.txt` | 2026-11-24 14:55 |
| HiFi tool run | `docs/design/tool-run-plan.md` | `71eecff`, 2026-09-30 21:07 | `benchmarks/results/runs/2026-10-01_tool_score.txt` | 2026-10-01 15:18 |
| M1 | `docs/design/m1-pofo-distance.md` | `d8e0cef` on `main`, pushed 2026-12-01 07:02:33 UTC (GitHub's record) | `benchmarks/results/runs/2026-12-01_m1_test_*.txt` | 2026-12-01 15:40 |

The "output first committed" times are from the development repository.
Tests 8, 9 and 10 were registered in one commit.
