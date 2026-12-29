# Compile the C files of FSDA for all platforms

You upload a C file to the branch **`mex-build`** of FSDA, and GitHub compiles it with MATLAB R2024b for the four
systems. You then download the compiled files. `master` is not touched. You need write access to the repository.

| Action | System | File to download | Extension |
|---|---|---|---|
| Mex Windows | Windows, 64 bits | `mex-mexw64` | `.mexw64` |
| Mex Linux | Linux, 64 bits | `mex-mexa64` | `.mexa64` |
| Mex Mac Intel | Mac with Intel processor | `mex-mexmaci64` | `.mexmaci64` |
| Mex Mac Apple silicon | Mac with M1 or later | `mex-mexmaca64` | `.mexmaca64` |

The four actions are separate: if one waits for a free computer or fails, the others go on.

## Steps

1. **Upload the C file** to its folder and commit directly to `mex-build`. Use the same name to replace an existing file.
   - [`toolbox/+aux`](https://github.com/UniprJRC/FSDA/upload/mex-build/toolbox/+aux): any file with extension `.c`
   - [`toolbox/utilities_stat/private`](https://github.com/UniprJRC/FSDA/upload/mex-build/toolbox/utilities_stat/private): only `DfM.C`
2. **Wait** in [Actions](https://github.com/UniprJRC/FSDA/actions). There is one row for each system. Ignore "Missing Links Finder".
3. **Download** the file at the bottom of the page of each run, under "Artifacts". It contains only the C files that were
   new or modified in your commit.
4. **Put them in FSDA:** add the C file and its compiled files to the same folder on `master`, in one commit.

Do not write `[skip ci]` in the message of the commit, or nothing starts.

## Compile all the C files again

- **For one system:** edit its file in `.github/workflows` (for example `build-mex-mac-intel.yml`; a change in a comment
  is enough) and write `[all]` in the message of the commit.
- **For all systems:** write `[all]` in the message when you upload a new or modified C file.

## If something goes wrong

| What you see | What to do |
|---|---|
| "Queued" for a long time | GitHub has no free computer of that type. Wait: the other systems are not affected. |
| "The job was not acquired by Runner" | Same reason. On the page of the run: "Re-run jobs", then "Re-run failed jobs". |
| Green, but no file to download | No C file was new or modified in that commit. |
| No new run | Wrong branch or folder, or `[skip ci]` in the message. |
| Red in the step that runs MATLAB | Click the job and read the error: the C code does not compile, or a check failed. |

If the Mac Apple silicon computers are not available, compile on your own Mac: `mex -outdir toolbox/+aux newmex.c`

## Checks

The files of the `quickselectFS` family are compared with `sort`. Other files are only compiled ("NOT CHECKED").
To check another file, say `newmex.c`, add to `_automation_tools` a function `check_newmex.m`, without arguments, that
stops with an error if `aux.newmex` gives a wrong result. It can use only MATLAB, not the toolboxes or FSDA.

## Rules for the C files

- Each file must be complete, with its own `mexFunction`. Its name is the name of the function.
- The repository is public: upload only code that can be distributed.

## Files

| File on `mex-build` | What it does |
|---|---|
| `.github/workflows/build-mex-*.yml` | One for each system: when it starts, and on which computer |
| `.github/workflows/build-mex.yml` | The common part, called by the four. The MATLAB release is written here |
| `_automation_tools/buildmexQuickselect.m` | Compiles and checks the files |
