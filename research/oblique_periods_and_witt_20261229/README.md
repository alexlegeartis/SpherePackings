# Oblique periods in 10D and alternative Witt runs in 11D

All minima are two and all densities are **center densities**. The comparison values in [Cohn's table](https://cohn.mit.edu/sphere-packing/) and [the MIT data archive](https://dspace.mit.edu/handle/1721.1/153311) are $5/128$ and $577/16384$. No larger unrestricted density was found.

## An 11D packing with four even levels per run

[Coordinates in TOML](four.toml) · [Construction](switches.md) · [Proof of the bound](witt.md)

The cell has **1154** sites, horizontal periods $2\mathbb Z^{10}$, and vertical period 32. It is primitive. It attains $577/16384$ and its contact numbers range from 20 to 557. The rational eight-level reference has maximum 558, distinguishing the two packings. They use the same Witt frame and the same four off-plane displacements on each side of a chain.

To shorten the runs, omit one matching pair from selected even levels and restore a singleton on every internal odd level of the corresponding run. Write $e_i=4$ or $5$ for the number of matching edges on each even level of run $i$. The complete rule for the available lengths in this construction is

\[
      m_i=4\big([e_{i-1}=5]+[e_{i+1}=5]\big)>0 .
\]

The cyclic word $5,4,4,5$ yields the file above. The construction also permits aperiodic choices at exactly the same density.

**Sharp bound with only the odd layers prescribed.** Keep the horizontal periods and the 36 Witt pentads at every odd height. Independently permute and complement those rows as in [the theorem](witt.md). All other sites may be chosen at arbitrary real positions and heights. The upper center density is $577/16384$. In periodic equality cases the same rule for sizes and lengths is necessary. It remains open here what happens if one changes the odd layers beyond these hypotheses or breaks the horizontal periods.

## Other bounds

[Binary layers and changes of angles](layers.md) give the following bounds for one binary code per level, with independent real translations and fixed horizontal periods $2\mathbb Z^n$.

| Dimension | Minimum gap for independent layers | Upper center density | Single repeated layer with a fixed oblique period |
|---:|---:|---:|---|
| 10 | $1/2$ | $5/128$ | Same upper bound at every positive pitch |
| 11 | $5/9$ | $9/256$ | Same upper bound at every positive pitch |

In particular a single repeated binary layer in 11D falls short by $1/16384$. Very closely spaced levels with independently changing codes and translations are outside these bounds. The last part of the note also treats tilting all periods while keeping their lengths and binary labels, or keeping five fixed triangular diagonal blocks and ternary labels.

## Verification

The full replay uses Python 3.10+ and GNU C++20 with libstdc++. Its tests use integer and rational arithmetic, and the executable is built in a temporary directory. On the development machine it takes about two minutes.

~~~sh
python3 -B verify.py
~~~

For the 11D result alone the following checks take a few seconds. The third is a separate reader that requires Python 3.11+ and verifies the Gram matrix, density, distances and contact counts from the TOML file without importing the generator.

~~~sh
python3 -B witt.py
python3 -B switches.py
python3 -B check_toml.py
~~~

The only external numerical bounds in the binary-layer argument are the standard [binary code size bounds](https://aeb.win.tue.nl/codes/binary-1.html). The odd-layer theorem and the coordinate verification use no code classification or external data files.
