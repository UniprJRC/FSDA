# Introduction
This folder contains the various build action scripts needed to create the 
MLTBX toolbox file for the FSDA toolbox. These functions can be called on 
both a local machine and in a github action to build the toolbox.

They are used by the `buildfile.m` function in the root of the repository
so that invokations of `buildtool doc` and `buildtool toolbox` generate doc 
searches and the toolbox build respectively.

# Github Release Procedure
To trigger a completely new release of the toolbox on `github` using the 
`upload-artifact.yml` workflow from the main branch of code do the following

1. Clone a completely clean version of the codebase from github using 
```
    git clone https://github.com/UniprJRC/FSDA.git
```
2. In that clean repo create the tag for the new release of the FSDA toolbox
```
    git tag -a -m "Release comment" 8.7.1.0
```
3. Push the new tags to github
```
    git push origin 8.7.1.0
```

####Update (June 2023)

A new possibility is to use `buildtool` feature inside MATLAB: to create a new release type the following in the command window
```
>> buildtool releaseToGithub(Version="8.7.1.0", Comment="This is a comment for the release")
```

Before it creates and pushes the tag, `releaseToGithub` stops if tracked files have
uncommitted changes (GitHub builds only the committed state). By default it also
builds the package of `HEAD` on your computer, as GitHub does (see `localRelease`
below), and stops if the build fails or if the package contains a folder or a file
that `createMLTBX.m` excludes. To skip this local build:
```
>> buildtool releaseToGithub(Version="8.7.1.0", Comment="...", TestLocally=false)
```

The folders and files left out of `FSDA.mltbx` are listed in the local function
`excludedFromPackage` at the end of `createMLTBX.m`: add a line there to leave out
another one. The GitHub build and `localRelease` both use this list.



This push of a git tag will trigger the `upload-artifact` workflow, since it specifies:
``` yaml 
on:
  push:
    # Sequence of patterns matched against refs/tags
    tags:
    - '*' # Push events to matching *, i.e. v1.0 or 18.6.1
```

This will trigger 3 different dependent workflows (`build-docsearch-v3`, `archive-build-artifacts`, 
`build-docker-container`) that run in that order. The first workflow simply builds pre-22a doc search folders for
the toolbox. The second is the toolbox packaging workflow which download the doc search from the first workflow,
builds the toolbox using the `buildtool` via `run-build`, and the final builds a docker container as described in `docker\README.md`.

These workflows can be seen in the github actions area of the repository, and if successful a new release
will be available on the [repo release page](https://github.com/UniprJRC/FSDA/releases). There will be the usual 
source code assets along with the `FSDA.mltbx` file for customer installation.

# Testing a release locally before publishing it

`buildtool toolbox` run in a working copy is NOT the same build as the GitHub
release: it packages every file on disk (for example `helpfiles/FSDAweb`,
untracked and modified files) and uses your MATLAB path and release.

To build on your computer the same `FSDA.mltbx` that `buildtool releaseToGithub`
would publish, without creating or pushing a tag, type
```
>> buildtool localRelease(Version="8.7.18")
```
This clones the committed `HEAD` into a temporary folder, restores the default
MATLAB path, sets `GITHUB_RELEASE_TAG` and runs the `toolbox` task of that clone,
exactly as `upload-artifact.yml` does. The result is
`toolbox/bin/FSDA-8.7.18-local-<commit>.mltbx`. Commit your changes first:
uncommitted and untracked files are not packaged (a warning lists them).

Use the MATLAB release of `MATLAB_RELEASE` in `upload-artifact.yml` (R2026b): the
local package is then the same as the one GitHub publishes. Releases up to 8.7.17
were built with R2024a. From R2025a `packageToolbox` stores the three apps as
extracted code instead of `.mlappinstall` installers and adds `README.md` and
`resources/*.json`; `compareMLTBX` allows for these format differences (and compares
the code of the apps) when a local package is compared with an older release.

To check the procedure against a published release:
```
>> buildtool localRelease(Version="8.7.17",Ref="8.7.17",CompareWith="FSDA-8.7.17-from-GitHub.mltbx")
```
`compareMLTBX` compares the two packages file by file. Only the files that
`builddocsearchdb` rewrites in every build (the `helpsearch-v4_en` index and
`custom_toolbox.json`, which records the build folder) are expected to differ.

# HTML help is online only

`FSDA.mltbx` does not contain the HTML help pages and their images
(`helpfiles/FSDA`) nor their style sheets, fonts and scripts (`helpfiles/includes`):
both are excluded in `createMLTBX.m`, like `helpfiles/XML`. They are
published at https://rosa.unipr.it/FSDA. The toolbox keeps `helpfiles/pointersHTML`:
one small page per function that redirects to the online page, indexed by
`builddocsearchdb` so that MATLAB Help search still finds FSDA functions.
`docsearchFS` (the "Link to the help page" in every function) opens the online page
when `helpfiles/FSDA` is not installed.
