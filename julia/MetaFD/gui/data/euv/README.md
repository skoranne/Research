# EUV optical-constant data (gui/server/euv_api.jl, EUV mirror page)

## Atomic scattering factors `*.nff`

The `<element>.nff` files are the Henke atomic scattering factors f1, f2 versus photon energy, as distributed by the
Center for X-Ray Optics (CXRO), Lawrence Berkeley National Laboratory:

- Source: `https://henke.lbl.gov/optical_constants/sf/<element>.nff` (index page:
  https://henke.lbl.gov/optical_constants/asf.html).
- Downloaded: 2026-12-18 (UTC) with `curl`, files unmodified.
- Elements: B, Be, C, La, Mo, N, Nb, O, Pt, Rh, Ru, S, Si, Ta, W, Y, Zr.
- Reference: B. L. Henke, E. M. Gullikson and J. C. Davis, "X-ray interactions: photoabsorption, scattering,
  transmission, and reflection at E = 50–30000 eV, Z = 1–92", Atomic Data and Nuclear Data Tables 54, 181–342 (1993).
  CXRO has updated several elements since 1993 from measurements (asf.html lists them): among those used here
  Mo, Si, Ru, Be, Nb, Y, Zr, La, Ta, W and Pt carry updates (e.g. Ru: Schlegel 2000; Mo 25–60 eV; Pt: Soufli et al.,
  J. Appl. Phys. 125, 085106 (2019); Y: Sae-Lao & Soufli, Appl. Opt. 41, 7309 (2002)). The header line of a file
  names the update where CXRO gives one.
- Format: `E(eV) f1 f2`, one row per energy; f1 = -9999 marks energies where f1 is not tabulated (skipped).
- Licence / terms: the CXRO pages state no licence for the tables. They are published by a US DOE national laboratory
  for public use and are reproduced in the open literature (Henke et al. 1993); we redistribute the unmodified files
  only so that results are reproducible offline, and cite the source. Confirm with CXRO before any redistribution
  beyond this repository.

## CXRO reference values `cxro_reference_13p5nm.txt`

δ and β at 13.5 nm from CXRO's own index-of-refraction calculator (`https://henke.lbl.gov/cgi-bin/getdb.pl`, form
`https://henke.lbl.gov/optical_constants/getdb2.html`; Scan = Wave 13.5–13.6 nm, Npts = 1), downloaded 2026-12-18 for
Mo (10.22 g/cm³), Si (2.33), MoS2 (5.06), Ru (12.41), B4C (2.52), C (2.2), MoSi2 (6.31), SiO2 (2.2), S (2.07).
They are the regression target of `gui/test/t_euv.jl` for the studio's own f1, f2 → δ, β computation (agreement
≤ 7e-4 relative).

## Densities

The material library (`LIBRARY` in `gui/server/euv_api.jl`) uses bulk densities. MoS2: 5.06 g/cm³ is crystalline 2H-MoS2;
sputtered / amorphous MoSx films are less dense and their stoichiometry varies, so the library also has `aMoS2` at a
nominal 4.5 g/cm³ (an assumption for sensitivity studies, not a measured value). a-Si: 2.2 g/cm³ (lower bound of
sputtered a-Si).
