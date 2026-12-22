# 39: Silicon &#151; CWFs parameters from projectability

- Outline: Compute the closest Wannier functions (CWFs) and
    the Wannier interpolated band structure of
    bulk crystalline silicon based on the closest Wannier method
    using pseudo-atomic orbitals (PAOs) in pseudopotential file.
    Similar to the SCDM method (see Tutorial [27](tutorial_27.md)
    and Tutorial [32](tutorial_32.md) for more details),
    the free parameters in the closest Wannier method, i.e.,
    $\mu_{\rm min}$, $\mu_{\rm max}$, $\sigma_{\rm min}$, $\sigma_{\rm max}$,
    can be estimated by fitting a window function to the projectabilities (See Ref. [@Vitale2019automated]).
    The number of CWFs is given by the number of PAOs in the
    pseudopotential, $8$ in this case.

- Directory: `tutorials/tutorial39/` *Files can be downloaded from
    [here](https://github.com/wannier-developers/wannier90/tree/develop/tutorials/tutorial39)*

- Input files

    - `silicon.scf` *The `pw.x` input file for ground state calculation*

    - `silicon.bands` *The `pw.x` input file for band structure calculation*

    - `silicon.bandsx` *The `bands.x` input file for extracting band structure eigenvalues*

    - `silicon.nscf` *The `pw.x` input file to obtain Bloch states on a uniform grid*

    - `silicon.pw2wan` *The input file for `pw2wannier90.x`*

    - `silicon.win` *The input file for `wannier90.x`*

    - `silicon_bandsdiff.gnu` *The gnuplot script to compare DFT and Wannier bands*

&nbsp;

1. Run `pw.x` to obtain the ground state of silicon

    ```bash title="Terminal"
    pw.x < silicon.scf > scf.out
    ```

2. Run `pw.x` to obtain the band structure of silicon

    ```bash title="Terminal"
    pw.x < silicon.bands > bands.out
    ```

3. Run `bands.x` to obtain a `silicon.band.gnu` file containing the band
    structure of silicon

    ```bash title="Terminal"
    bands.x < silicon.bandsx > bandsx.out
    ```

4. Run `pw.x` to obtain the Bloch states on a uniform k-point grid

    ```bash title="Terminal"
    pw.x < silicon.nscf > nscf.out
    ```

5. Run `wannier90.x` to generate a list of the required overlaps (written into the
    `silicon.nnkp` file).

    ```bash title="Terminal"
    wannier90.x -pp silicon
    ```

6. In order to use the PAOs in the pseudopotential file for the projections,
   one need to specify `atom_proj = .true.` in the input file for `pw2wannier90.x`.

    ```vi title="Input file"
    &INPUTPP
        outdir     =  './out/'
        prefix     =  'silicon'
        seedname   =  'silicon'
        write_amn  = .true.
        write_mmn  = .true.
        !write_unk  = .true.
        atom_proj = .true.
    /
    ```

7. Run `pw2wannier90.x` to compute the overlap between Bloch states and
    the projections for the starting guess (written in the `silicon.mmn`
    and `silicon.amn` files).

    ```bash title="Terminal"
    pw2wannier90.x < silicon.pw2wan > pw2wan.out
    ```

8. Optionally estimate window parameters by fitting the projectabilities with the window function
    $$
    \begin{align}
    & w(\varepsilon;\mu_{\rm max}, \mu_{\rm min}, \sigma_{\rm max}, \sigma_{\rm min})
    = \frac{1}{e^{(\varepsilon - \mu_{\rm max})/\sigma_{\rm max}} + 1}
    + \frac{1}{e^{(\mu_{\rm min} - \varepsilon)/\sigma_{\rm min}} + 1}
    - 1 + \delta, \qquad (\delta = 10^{-12}).
    \end{align}
    $$
    The projectability of each Bloch state $\psi_{n{\bf k}}$ onto
    the PAOs in the pseudopotential $\{\phi_{m}\}$ is defined by
    (See Eq. (22) in Ref. [@Vitale2019automated])
    $$
    \begin{equation}
    p_{n\bf{k}} = \sum_{m} |\langle \psi_{n{\bf k}}|\phi_{m {\bf k}}\rangle|^{2}.
    \end{equation}
    $$

    The Python script requires NumPy and lmfit (for example,
    `python3 -m pip install numpy lmfit` in a Python virtual environment).
    Run `fit_cwf_parameters.py` to obtain suggested parameters,
    $\mu_{\rm max}^{\rm opt}
    = \mu_{\rm max}^{\rm fit} - 3 \sigma_{\rm max}^{\rm opt}$,
    $\mu_{\rm min}^{\rm opt}$, $\sigma_{\rm max}^{\rm opt}$,
    and $\sigma_{\rm min}^{\rm opt}$
    (See Ref. [@Vitale2019automated])

    ```bash title="Terminal"
    python3 ../../utility/fit_cwf_parameters.py silicon
    ```

    The initial guesses for the fit are the minimum and maximum input eigenvalues,
    0 eV, and 1 eV for `mu_min`, `mu_max`, `sigma_min`, and `sigma_max`,
    respectively. Override any subset on the command line, for example:

    ```bash
    python3 ../../utility/fit_cwf_parameters.py silicon --mu-min -6 --sigma-min 0.2
    ```

    When the lower edge has already been chosen, we recommend fitting only
    `mu_max` and `sigma_max`. Use `--fix-lower` to hold `mu_min` and
    `sigma_min` at their supplied values (or their defaults if omitted).
    To use the lower edge specified in the distributed silicon input (-15 eV and zero smearing), run:

    ```bash
    python3 ../../utility/fit_cwf_parameters.py silicon --fix-lower --mu-min -15 --sigma-min 0
    ```

    Without `--fix-lower`, all four parameters vary during fitting.

    Each invocation writes its suggestions to `cwf_parameters.dat` and its
    projectabilities and window weights to `p_w_vs_e.dat`. Save these files
    before trying another fit if you want to compare the results.
    For example, the default four-parameter fit with Quantum ESPRESSO 7.6 gave:

    ```bash title="Terminal"
    # Suggested parameters for manual review:
    cwf_mu_max       = 5.166746827685767
    cwf_mu_min       = -5.69924196771542
    cwf_sigma_max    = 2.673064744951792
    cwf_sigma_min    = 0.0
    ```

    Compare the projectabilities and window weights in your output with
    the example in [Silicon Fit](#fig:silicon_fit).

    <figure markdown="span" id="fig:silicon_fit">
    ![Silicon Fit](./silicon_fit.webp){ width="500"}
    <figcaption> Each blue dot represents the projectability as defined
    in Eq. (2) (See Eq. (22) in Ref. [@Vitale2019automated]).
    The yellow dotted line shows the fitted window function.
    The vertical red line represents the value of
    $\mu_{\rm max}^{\rm fit}$ while the vertical green
    line represents the optimal value of $\mu_{\rm max}^{\rm opt}$,
    i.e. $\mu_{\rm max}^{\rm opt}
    = \mu_{\rm max}^{\rm fit} - 3 \sigma_{\rm max}^{\rm opt}$.
    The vertical black line represents the Fermi energy.
    </figcaption>
    </figure>

9. Review the suggested window against the projectabilities, choose the four
    values you want to use, and set them in `silicon.win`. You can also choose
    the window directly and skip the fit.
    For the fixed-lower-edge fit on the same silicon data, the suggested inputs were

    ```vi title="Input file"
    cwf_mu_max    = 5.166745767209321
    cwf_mu_min    = -15.0
    cwf_sigma_max = 2.673065114529166
    cwf_sigma_min = 0.0
    ```

10. Run `wannier90.x` to compute the CWFs.

    ```bash title="Terminal"
    wannier90.x silicon
    ```

    Inspect the total spread in the final state in `silicon.wout`. In this
    silicon example both fits gave a total spread of 31.66098 Å², and the
    interpolated energies in their `silicon_band.dat` files differed by at
    most 0.000001 eV along the specified path. Both lower edges lie below
    the lowest input eigenvalue, so the zero-width lower factor is one for
    every sampled state.
    The CWFs are obtained without any iterative calculations,
    significantly reducing the computational costs.
    Compare the interpolated bands with the DFT bands in the next step.
    The spreads of CWFs need not be minimal because the method optimises
    proximity to the trial orbitals.

11. Run `gnuplot` to compare DFT and Wannier-interpolated bands, this
    will generate a PDF file `silicon_band.pdf`, see
    Fig.[Bands comparison](#fig:silicon_band_pao).

    ```bash title="Terminal"
    gnuplot silicon_bandsdiff.gnu
    ```

    <figure markdown="span" id="fig:silicon_band_pao">
    ![Bands comparison](./silicon_band_cwf_pao.webp){width="500"}
    <figcaption> Comparison of band dispersions obtained from
    DFT calculations (grey solid lines) and Wannier interpolation using
    closest Wannier method (red dashed lines).
    </figcaption>
    </figure>

12. (Optional) Clean up all output files

    ```bash title="Terminal"
    make clean
    ```

## Further ideas

- To plot the CWFs, uncomment the following lines in
    `silicon.pw2wan`

    ```vi title="Input file"
    !write_unk = .true.
    ```

    and `silicon.win`

    ```vi title="Input file"
    !wannier_plot = .true.
    !wannier_plot_supercell = 3
    ```
