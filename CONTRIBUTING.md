# Contributing

Improvements to the design skill, the simulator, the terrain sources and the texts are welcome. You do not need to be a
programmer: a site where the plan came out wrong is as useful as code.

## Report a bad plan

Open an issue with the map or a screenshot, what is wrong, and what you would draw instead. Share the outline of the land
only if you are happy for everyone to see it. A public place with similar terrain works too.

## Send a change

1. Keep one idea per pull request and say what it should improve.
2. Run the tests:
   ```bash
   bash skills/keyline-design/scripts/run.sh --test
   bash skills/keyline-simulation/scripts/run.sh --test
   ```
3. If the change can alter a drawing or the water model, run the benchmark on `main` and on your branch, and paste both
   tables into the pull request:
   ```bash
   bash benchmarks/run.sh
   ```
4. Add a test that fails without your change.

A change to the drawing rules is kept when no plan loses a geometry check and the plans get better on the measures that the
pull request names. A change to the water model has to keep the water balance closed and explain itself with physics, not
with a better-looking result. One site can mislead, so a gain on one benchmark and a loss on another needs a reason.

## Rules

- English everywhere: code, comments, file names, texts.
- No private data: no outlines, names or terrain of land whose owner has not agreed.
- Give the source and the licence of data and rules. Do not add data under a non-commercial licence.
- Mark a claim without a source as an inference or an experiment.
- Do not commit terrain models. Add the source and the download step.

A maintainer reads every pull request, runs the measurement again and decides. Tests run without secrets, and for a first
contribution they start after a maintainer's approval.
