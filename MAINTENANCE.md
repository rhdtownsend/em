# EM Maintenance

Notes for EM maintainers on recurring tasks.

## Making a release

In the steps below, `X.Y` stands for the new version number (e.g.,
`2.0`).

EM has no submodules (ForUM comes from the GYRE installation), so the
source archives that GitHub generates for each tag are complete, and
no release tarball needs to be built.

### 1. Bring `master` up to date

Make sure all pull requests intended for the release have been merged,
then

```console
$ git checkout master
$ git pull
$ git status
```

`git status` should show no uncommitted changes to tracked files.

### 2. Check the MESA and GYRE versions

The versions of MESA and GYRE that EM is built against are set by the
`Version:` lines in `src/pkgconfig/mesa.pc.in` and
`src/pkgconfig/gyre.pc.in`, and repeated in the `Requires.private:`
line of `src/pkgconfig/em.pc`. Check that these are the versions the
release should use, and that the two places agree.

If MESA is being bumped, check whether the new MESA release includes
the fix in `patches/mesa-*-double-points.patch`; if it does, delete the
patch and the paragraph about it in `CLAUDE.md`.

Also check that the minimum MESA SDK version in `build/Make.inc` is
right for the chosen MESA version.

### 3. Check the source

With the MESA SDK initialized and `MESA_DIR` and `GYRE_DIR` pointing at
the matching builds, do a clean build in debug mode:

```console
$ make clean
$ make DEBUG=yes
```

The build should complete without new warnings. Then run

```console
$ make check_src
$ make -C build linter
```

and fix any problems they report.

### 4. Run the end-to-end checks

EM has no unit test suite; instead, run the two frontends (both run
full MESA+GYRE evolutions, so they are slow):

```console
$ bin/em_test
```

and, from a folder containing an `obs.dat` for a star with known
results,

```console
$ bin/testffamp2 <params...>
```

Check `testffamp2` with both the frequency-ratio chi-squared
(`isflag == 0` in `obs.dat`) and the surface-corrected frequencies
(`isflag != 0`). Compare the best models and chi-squared values with
those from the previous release, and investigate any unexpected
changes.

Finally, do a clean optimized build, which is what users get:

```console
$ make clean
$ make
```

### 5. Create a release branch

```console
$ git checkout -b release-X.Y
```

### 6. Update copyright years

Run

```console
$ scripts/fix_copyrights.sh
```

This updates the copyright notices in the files below `src/` (except
the legacy AMP code in `src/amp`) so that their year ranges end in the
current year (e.g., `Copyright 2016-2026` or `Copyright 2026`). To use
a different year, give it as an argument (e.g.,
`scripts/fix_copyrights.sh 2027`).

### 7. Update the version number

Between releases, the `Version:` line in `src/pkgconfig/em.pc` reads
`P.Q+dev`, where `P.Q` is the previous release (meaning development
beyond `P.Q`). Change it to `X.Y`. (This is currently the only place in
EM that records its own version.)

To catch any stragglers, run

```console
$ git grep -n '+dev'
```

Commit the changes from steps 6 and 7 to the release branch.

### 8. Tag the release

Tag the final commit on the release branch, and push the branch and
the tag:

```console
$ git push -u origin release-X.Y
$ git tag -a vX.Y -m 'Release X.Y'
$ git push origin vX.Y
```

### 9. Publish the release

Create a draft GitHub release for the tag, with notes generated from
the pull requests merged since the previous release:

```console
$ gh release create vX.Y --draft --title 'Release X.Y' --generate-notes
```

On GitHub, open the draft release, edit the notes (mentioning the MESA
and GYRE versions EM requires, and whether the MESA patch is needed),
and publish it. Then merge the release branch into `master`.

### 10. Return to development

On `master`, change the `Version:` in `src/pkgconfig/em.pc` to
`X.Y+dev`, and commit.
