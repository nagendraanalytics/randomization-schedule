# Randomization schedule

Compares ways to randomize a clinical trial and makes a repeatable schedule.

- **Setup:** two to six groups with any whole-number ratio, up to 200 sites, and factors such as age group or disease stage.
- **Methods:** simple, permuted blocks of one size or mixed sizes, and minimization (Pocock and Simon).
- **Comparison:** how far off target the groups drift, overall and within factors, and how often someone could guess the next treatment.
- **Downloads:** the full schedule in Excel, and a separate blinded list with no treatments, blocks or seed.
- **Repeatable:** the same setup and seed always give the same schedule, shown by a short fingerprint. Adding a site leaves the other sites' lists unchanged if the places per list are set.
- **Wording for the protocol,** with block sizes left out on purpose.

Everything runs in the browser. There is no server, no key and no network access.

## Checks

The tests compare guessing and balance with exact results: the convergence formula for fixed blocks, the binomial for simple randomization, and Efron's biased coin for minimization with a single group of people. They also check that every block holds the right mix, that all block orders are equally likely, and that the blinded file gives nothing away.

## Limits

Proof of concept, not validated. For planning, teaching and test data. **Do not use it to enrol real participants.** A real trial needs a validated system and a schedule that stays hidden from everyone who enrols people. Minimization is shown as a made-up example, because it has to run live as people join. The setup and seed are saved in the browser, so anyone using the same browser can see the schedule.

## Change it

    python3 build.py               # joins src/ into index.html
    node --test "tests/*.mjs"      # runs the checks

GitHub Pages serves `index.html` from the main branch.
