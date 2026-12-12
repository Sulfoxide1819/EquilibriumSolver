# Neutral-air thermodynamic data audit

Source: L. V. Gurvich et al., Thermodynamic Properties of Individual Substances,
ed. V. P. Glushko, 3rd ed., vol. I, book 1, Nauka, 1978 (Russian edition).
Page numbers refer to printed pages.

## Confirmed corrections (be8d489)

- N, table 13.1, p. 279: ^2P_3/2 energy 28239.306 -> 28839.306 cm^-1.
- NO, p. 290: D0 638191 -> 626840 J/mol (source uncertainty 120 J/mol).
  The implemented vibrational partition function uses excitation energies
  relative to the vibrational ground level. The old value may have used De
  instead, but its provenance is unconfirmed.
- Independent modern NO measurement: Gong, Wang, Mo, J. Phys. Chem. Lett.
  (2026), DOI 10.1021/acs.jpclett.6c00350: 626.8064 +/- 0.0024 kJ/mol.
  The code retains the 1978 source value for consistency.

## Retained data and model limitations

- O: energies and weights agree with table 4.1 (p. 90).
- N2: D0 = 941.580 kJ/mol is consistent with 941.636 +/- 0.60
  kJ/mol (p. 284). Table 13.2 (p. 281) gives omega_e = 2358.027 cm^-1,
  whereas JSON uses 2358.57 cm^-1. JSON has no explicit electronic
  levels, so the current model uses Q_el = 1. Excited states are omitted.
- O2: the seven electronic state energies agree with table 4.2 (p. 93).
  D0 = 493.580 kJ/mol agrees with the p. 96 footnote (493.579 +/- 0.18).
  B = 1.4377 cm^-1 is compatible with a ground-vibrational rotational
  constant B0, rather than Be = 1.445622 cm^-1.
- NO: table 13.5 (p. 288) supports the two stored electronic term energies;
  other states and ground-term fine structure are not resolved in JSON.
- N2 and NO currently use harmonic vibration; O2 uses an anharmonic model.
  These choices are held fixed in the electronic-spectrum comparison.
- Molecular electronic energies are Te in the source tables. The current
  factorized model applies the same rotational/vibrational factors to all
  electronic terms, unlike the state-specific summation in the reference.
  Do not describe the available-level reference model as exact.
- Current audit does not establish a validated high-temperature limit or
  the accuracy of omitted terms. The scope is N, O, N2, O2, NO only.

## Next steps

Re-run all three air smoke tests with the corrected database, keeping
the old CSVs for comparison. Verify binary dissociation cases before
the main electronic-spectrum series. Compare reference thermochemistry
with independent tabulations and quantify the remaining molecular
approximations. No solver changes in this audit.
