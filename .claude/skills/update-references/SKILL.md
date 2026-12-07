---
name: update-references
description: Regenerate the "ref_condition" blocks of the rbd regression examples (examples/*.json) after an understood, intended change in results. Reports what changes per quantity and asks the user before writing. Use when the user asks to update or regenerate the regression references; never to make failing tests pass.
---

# Update the regression references

The regression tests (`rbd_*`) compare the final state of `test_rbd` with the
`"ref_condition"` stored in `examples/*.json`. These references may only be
regenerated for a change in results that is understood and explained (e.g. a
fixed bug or a changed convention), never just to make a failing test pass.

1. **Know why the results change.** If the reason is not clear from the
   conversation, find it first (compare with the last commit, check the
   exact tests in `test_exact`) and explain it to the user. If the exact
   tests fail, stop: fix the code, not the references.

2. **Build `test_rbd`** (any configuration, e.g. without preCICE):

   ```sh
   cmake -S . -B build-check/no-precice -DCMAKE_DISABLE_FIND_PACKAGE_precice=ON
   cmake --build build-check/no-precice -j 8 --target test_rbd
   ```

3. **Report the changes, without writing:**

   ```sh
   python3 examples/update_references.py build-check/no-precice/test_rbd
   ```

   It prints, per example, `unchanged` or `CHANGED` with the largest change
   per quantity (t, x, v, w, R). Show this to the user with your explanation
   of the cause. Changes in examples that should not be affected by the code
   change are a warning sign: investigate before continuing.

4. **Ask the user** whether to write the new references.

5. **Write and verify** (only after the user agreed):

   ```sh
   python3 examples/update_references.py build-check/no-precice/test_rbd --write
   (cd build-check/no-precice && ctest -R rbd_ --output-on-failure)
   ```

   Then show `git diff --stat examples/`. Do not commit unless asked.
