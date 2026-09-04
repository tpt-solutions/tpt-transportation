# Contributing

Thanks for your interest in contributing to TPT Transportation.

## Workflow

1. Fork the repository.
2. Create a feature branch: `git checkout -b feat/my-change`.
3. Make your changes.
4. Sign off your commits (see below).
5. Open a pull request against `master`.

## DCO Sign-Off

All commits must include a `Signed-off-by:` trailer. This is the [Developer Certificate of Origin](https://developercertificate.org/) — by signing off you certify that you wrote the change or have the right to submit it under the project's license.

Add it to your commits with:

```sh
git commit -s -m "Your commit message"
```

## Coding Style

- `cargo fmt` before pushing.
- `cargo clippy --workspace --all-targets -- -D warnings` must pass.
- `cargo test --workspace` must pass.
- New physics models or major API changes must include an RFC under `rfcs/` before landing.

## Tests

- Unit tests live next to the code (`#[cfg(test)] mod tests`).
- Verification tests against analytical benchmarks are required for any new physics model (see `spec.txt` §8).

## License

By contributing you agree your contribution is licensed under MIT OR Apache-2.0, dual-licensable at our option.