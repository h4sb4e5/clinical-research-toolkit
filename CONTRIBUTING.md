# Contributing

Thank you for your interest. Contributions in English or Spanish are welcome.

1. Open an issue describing the bug or the method you want to add.
2. Add the function with a docstring that says what it computes and which method it uses.
3. Add tests that compare the result with an independent calculation (SciPy, a closed-form formula or a published worked example with its reference).
4. Run `pytest` before opening a pull request.

Rules:

- Use synthetic data only. Never commit real patient data or identifiers.
- Do not change results silently: if a method changes, explain why in the pull request.
