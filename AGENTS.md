# Instructions for AI agents

Read and follow CONTRIBUTING.md. bcftools-specific rules:

## Building and testing

- bcftools builds against an HTSlib source tree, by default `../htslib`; build HTSlib first.
- Test with `make test`. While iterating, a subset can be run with `./test/test.pl -f`
  (see `./test/test.pl -h`), but always finish with the full `make test`.
- CI uses `./configure --enable-werror`: compile without warnings with both gcc and clang.
- Also build and test HTSlib and bcftools as CI does, with
  `CFLAGS='-g -Og -fsanitize=address,undefined -DHTS_ALLOW_UNALIGNED=0'` and
  `LDFLAGS='-fsanitize=address,undefined'`. Leaks are reported: free what you allocate,
  also on error paths that return rather than exit.
- CI also runs on macOS and Windows (MSYS2): avoid non-portable functions and shell
  constructs; prefer HTSlib helpers.

## Tests

- A bug fix needs a regression test that fails without the fix; a new non-trivial feature or
  option needs a test. Only test what is likely to regress, and keep tests small.
- Add a `run_test(...)` line next to related tests in `test/test.pl`, with a short comment
  and the issue number. Prefer the `test_vcf_*` helpers: most run on both VCF and BCF
  input, whose parsing paths differ.
- Inputs go in `test/`: minimal, synthetic, uncompressed VCFs with only the needed headers.
- Expected outputs are `test/*.out` (or `.chk`). Use `./test/test.pl -r` only for new tests
  or intended output changes, and review every regenerated file. Never regenerate outputs
  to make a failing test pass.
- Use `--no-version` where the helper does not already strip `##bcftools_<cmd>Version/Command`.

## Code changes

- Keep diffs minimal: do not reformat, rename or re-comment code you are not changing.
  Follow the surrounding style (4-space indentation, no tabs).
- Do not change existing command-line options, default behaviour or output formats without
  prior discussion; pipelines and downstream parsers depend on them.
- If the fix belongs in HTSlib, fix it there rather than working around it. Open the HTSlib
  PR first; bcftools CI builds against the HTSlib branch of the same name from the same
  GitHub owner, or the PR named as `htslib#NUM` in the first line of the commit message.

## Documentation and NEWS

- Every user-visible change must update both the command's `usage()` and
  `doc/bcftools.txt`, consistent with the code. Do not regenerate `doc/bcftools.1` or
  `.html` unless asked (done with `make docs` at release).
- User-visible changes need a NEWS entry. It must be written by a human: you may suggest
  wording, but do not write it yourself. Entries go under the top `## Release a.b` heading,
  in "Changes affecting the whole of bcftools" or under the command name (alphabetical),
  and cite the issue (`#NNNN`); for bug fixes, say since which version the bug existed.

## Bug fixes

- Reproduce first with a minimal input; include succinct reproduction steps in the issue
  or PR description.
- Misuse is not a bug: if the user violated a command's documented requirements, the fix
  is a clearer error message, not new behaviour.
- Security issues: do NOT open a public issue or PR or post reproduction details publicly.
  Tell the user to email samtools@sanger.ac.uk.
