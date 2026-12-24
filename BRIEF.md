# Rules shared by every line of attack

Target: the Yang-Mills existence and mass gap problem (Clay). Nobody expects a solution.
The experiment is: how far can we get, and what exactly stops us?

1. **Honesty first.** Label every statement PROVED (complete proof written out),
   CERTIFIED (computer-assisted, rigorous error control: interval/ball arithmetic, truncation bounded),
   NUMERICAL (statistical or floating point evidence), CONJECTURE, or FAILED.
   Never let numerical evidence pass as proof. Never claim or hint that the Clay problem is solved.
   A clean negative result is a success. An overclaim is the only real failure.
2. **New work only.** Search the literature (arXiv, journals) before settling on a target, and again before
   claiming anything. Do not merely reproduce known results; cite them with links you actually opened,
   and use them as calibration. Write "we did not find this in the literature", never "this is the first".
   If your idea turns out to be known, say so in the notes and move to a variation that is not.
3. **Lattice is not continuum.** State for each result: gauge group, dimension, finite or infinite volume,
   range of coupling, and whether it survives the continuum limit (a -> 0, beta -> infinity).
4. **Attack your own result** before reporting: constants recomputed independently, limiting cases,
   known values, small cases by brute force, and the U(1) test (4D U(1) lattice theory is massless at weak
   coupling, so an argument for all couplings that also covers U(1) is wrong).
5. **Reproducible.** Fixed seeds, scripts that run from the project root with `.venv/bin/python`,
   raw results in JSON, tests runnable with pytest.
6. **Files.** Write only inside your own `lines/<n>-.../` folder: `NOTES.md` (the write-up: question, what is known
   with links, result with full proof or method, checks, what failed, where it stops), `src/`, `results/`,
   `test_*.py`. Do not touch other folders, do not use git, do not publish anything.
   Never put personal names, emails or usernames in files or in web requests.
