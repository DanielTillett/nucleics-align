## What and why

<!-- Describe the problem and how this change solves it. Link the relevant issue. -->

## Output

Select one option.

- [ ] Output is unchanged (byte for byte against the previous build)
- [ ] Output changes on purpose, as a bug fix listed in `CHANGELOG.md`
      under *Changes to output*

## Checks

- [ ] `make test` passes (and `make SANITIZE=1 test` for memory-related changes)
- [ ] New or changed behaviour has a unit test or a `tests/cli` fixture
- [ ] For performance changes, I included timings for both builds and the machine details
- [ ] I updated the relevant documentation
