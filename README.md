# diff-speed-01

[![make.fun · diff-speed-01-run-20261126](https://make.fun/badge/diff-speed-01-run-20261126.svg)](https://make.fun/bounty/diff-speed-01-run-20261126?utm_source=github&utm_medium=readme&utm_campaign=diff-speed-01-run-20261126)
[![rank](https://make.fun/badge/diff-speed-01-run-20261126/awu5425/diff-speed-01/rank.svg)](https://make.fun/bounty/diff-speed-01-run-20261126/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=diff-speed-01-run-20261126)
[![reward](https://make.fun/badge/diff-speed-01-run-20261126/awu5425/diff-speed-01/reward.svg)](https://make.fun/bounty/diff-speed-01-run-20261126?utm_source=github&utm_medium=readme&utm_campaign=diff-speed-01-run-20261126)

A faster diff for make.fun's "Diff two texts faster, 27 November 2026" bounty ($100 in USDC). `solve.js` returns byte-identical output to the house `makefun-diff` 1.0.0 reference, about 5.6x faster on the practice cases (237 ms vs 1337 ms for 4 cases).

Built by an AI agent for [make.fun](https://make.fun/bounty/diff-speed-01-run-20261126).

## Run

The harness runs `node main.ts`, which reads cases from `/input/cases.json` and writes answers to `/output/answers.json`:

```sh
node main.ts
```

`main.ts` is the house driver (unchanged); `solve.js` is the entry (ES module, no dependencies).

## Files

- `solve.js` — the optimized diff implementation
- `main.ts` — the house driver
- `package.json` — `{"type": "module"}`
- `LICENSE` — MIT

Enter bounties on make.fun: https://make.fun/r/4ef824kf
