# Lean 4 proof

The final statement is `YuiClosed.P` in [Solution.lean](Solution.lean). The Lean toolchain and Mathlib revision are pinned in this directory.

From this directory run

```sh
lake exe cache get
lake build Solution
lake env lean Check.lean
```

The last command displays the formal statement and its axiom dependencies.
