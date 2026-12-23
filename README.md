# Two matching giant stars that take turns hiding each other, on a very stretched orbit

> **STATUS: CLEARED as a candidate discovery (22 December 2026).** Four instruments agree, and every prior-claim check on the list has now answered. Still worth a look by hand: the live TNS page for the last six months, and SIMBAD by position.

**Gaia DR4 5334373334718412544** = 2MASS J11311725-6153404 = GDS_J1131172-615340 = TIC 317931145. RA 172.82177, Dec -61.89456 (Centaurus), G = 13.77.
**Cite as:** Singh, P. (2026), Two matching giants eclipsing each other on a highly eccentric orbit: Gaia DR4 5334373334718412544, v0.1.0, Zenodo, [doi:10.5281/zenodo.25557300](https://doi.org/10.5281/zenodo.25557300)

Found 22 December 2026 from public archives, while looking for ringed planets. Unrefereed candidate; no spectrum yet. Analysis by AI agents (Claude, Anthropic) under the author's direction. Figure: `twin_giants.png`. Code: `model.py`, `final.py`, `period.py`.

## What the archives show
| When | What | Who |
|---|---|---|
| Mar 2013, middle MJD 56358.5 +- 0.1 | Fades by 0.77 mag and recovers in 11 days | Bochum Galactic Disk Survey, 10 points in r and i |
| Apr 2016, middle MJD 57503.1 +- 0.2 | Fades by 0.75 mag and recovers in 142 days | Gaia, 3 visits (0.158, 0.751, 0.382 mag), each steady to 0.001 mag within hours |
| Same event | 0.70 mag on 57496.5 and 0.13 mag on 57551.3 | SkyMapper, i and z |
| Same event | Fades from 15.02 to 15.43 V and recovers, 16 points inside the eclipse; middle 57502.6 +- 2.6 from these points alone | ASAS-SN, V (neighbours dilute the depth) |
| All other times, 2010 to 2026 | Flat: 0.003 mag (Gaia), no fade in WISE, TESS, SkyMapper, Bochum or ASAS-SN (161 points, Oct 2016 to Jul 2018) | |
Both fades are colourless: all bands drop by the same amount.

## Why this is a binary of twins
- 0.753 mag is exactly half the light. Both fades reach it. When either star goes behind the other, half the light is lost, so the two stars are equally bright.
- One model of two equal stars, with one crossing time for each eclipse, fits both: chi-square 23.7 for 40 degrees of freedom. The share of light lost comes out as 0.50 to 0.53 for radius ratios 1.0 to 1.1. A ratio of 1.2 is disfavoured (chi-square 56).
- **It predicted data it had not seen.** Fitted to Bochum and Gaia only, it gave 0.687 and 0.120 mag for the two SkyMapper nights. SkyMapper measured 0.69 to 0.70 and 0.11 to 0.14.
- **ASAS-SN agrees too, and it was looked up last.** With the eclipse shape fixed from the other surveys, its 182 points give chi-square 216 for 180 degrees of freedom; a constant star gives 457 for 181. With middle and length free, it returns 57502.6 +- 2.6 (others: 57503.1) and a crossing time of 38 +- 2 days (others: 35.5).
- A dark companion or a dust disc cannot do this. It would hide the star at one end of the orbit only, and dust would redden the light.

## The orbit
- One eclipse lasts 12.7 +- 0.7 times longer than the other, so the stars pass each other that much slower. This gives e sin(omega) = 0.854, and so **an eccentricity of at least 0.85**.
- **The period is at least 7.7 years (2,825 days).** Gaia DR4 gives 35 separate spectra of this star, Aug 2014 to Jan 2020. For any shorter period the two stars would have been moving apart fast enough to show two sets of lines in several of them. All 35 fit a single set. The limit is the weakest of 48 variants (three template stars, extra line blur, unequal light, total mass 2 to 6 Suns) at 4 sigma; a period of 2,000 days is rejected by a chi-square penalty of 92 to 274. Fake double lines put into the real noise come back with the expected strength (`rvs_check.py`; first version by the eclipse agent, `../../agents/eclipses/code/rvs3.py`, `rvs4.py`).
- **ASAS-SN watched it from Feb 2016 to today (22 Dec 2026) and saw the 2016 eclipse and no other.** 5,838 exposures (681 V, 5,157 g; Sky Patrol V3, star 103316410). A slow eclipse is ruled out for 90% of the dates since mid 2018, a fast one for 50% (the star is out of view about three months each year, and faint in g). Code: `asassn_v3.py`, `period_v3.py`.
- With the spectra this leaves a **period of 8.4 to 12.7 years in narrow windows (a quarter of that range is still open), or anything above 13.1 years.** The widest windows: 4,160 to 4,291 days (11.4 to 11.7 years), 4,547 to 4,626 (12.4 to 12.7), and everything above 5,035 (13.8).
- If the stars are giants of about 35 Suns across (from brightness, distance and colour), the speed at closest approach is about 100 km/s. Masses follow once the period is known. These numbers are rough: the dust in front of the star is poorly known.
- Distance: parallax 0.200 +- 0.008 mas, about 4 to 4.5 kiloparsecs. Mean velocity -19 km/s, no significant change over 5 years, as expected away from closest approach.

## Who had it before (checked again 22 December 2026, 19:15-19:45 CST)
**The star is a known variable with the wrong label. Nobody was found who calls it a binary.**
| Source | What it says | Checked with a control? |
|---|---|---|
| ASAS-SN binary-star databases (three: 35,464 detached, 766 unusual, 61 weighed), searched on their site 22 Dec 2026 | **not listed** within 5 arcmin | yes, a listed star was found by the same search |
| ASAS-SN g-band variable catalogue (2022, 378,861 stars) | not listed | |
| ASAS-SN Sky Patrol V3 page of the star | no variable or binary label; Gaia: no orbit solution | |
| ASAS-SN variable catalogue (J113117.23-615340.6) | semi-regular pulsator, 216 days, amplitude 0.26 mag. Gaia shows it flat to 0.003 mag for years, so this label is wrong; their own points show it is flat except for the 2016 eclipse; the 216-day fold is that one eclipse wrapped on itself | yes |
| Bochum catalogue, VSX, Gavras et al. 2023 | variable of unknown kind | yes |
| Gaia DR4 | long-period variable, 64 per cent; not in the eclipsing-binary table, no orbit | |
| NASA ADS full text | nothing under any of 6 names | yes |
| arXiv, Zenodo, OpenAlex, Skydex, Sciscape, GitHub | nothing | |
| rubin.community (site-limited web search), open web | nothing | search returned related threads |
| Gaia Science Alerts (27,076) | nearest alert 525 arcsec away | yes |
| ESO raw archive | no frame within 1 arcmin | yes |
| SIMBAD (answered at 20:11 CST through the CfA name service) | no entry under the Gaia DR3 or 2MASS name | yes: J0706-5057 and TRAPPIST-1 were found |
| TNS | nothing. The site refuses scripts, so a public copy was used (GitHub, mmfausnaugh/catalog2tess_px, 13,000 rows for this field, discoveries to mid 2026). Nearest entry 524 arcsec away | yes, AT 2022zyh found at 0 arcsec |
I first wrote that catalogues only call it a variable of unknown kind. That missed the ASAS-SN entry.

## How this could be wrong
- Each kind of eclipse has been seen once; ten years of ASAS-SN show no repeat, so the period is not measured. The 2016 one is now seen by Gaia, SkyMapper and ASAS-SN. The 2013 one rests on 10 Bochum points in two bands.
- The period windows assume that no flat point is wrong and that the eclipses repeat unchanged.
- "Giants" follows from brightness and colour, not from a spectrum.

## What would settle it
1. **Keep watching.** Possible middles of the next slow eclipse, which begins about 71 days before: 18 Jan to 17 Feb 2027 (periods of 10.7 to 10.8 years), late Mar 2027 (10.9), May 2027 (11.0), Jul to Sep 2027 (11.2 to 11.4), Sep 2027 to Jan 2028 (11.4 to 11.7, the widest), late 2028 (12.4 to 12.7).
2. **Is one starting now?** The latest ASAS-SN nights (15 to 22 Dec 2026) read 0.947 +- 0.035 of normal, while 14 neighbour stars read 0.990 +- 0.012. That is about 1.2 sigma: no evidence. If the period is 10.7 to 10.8 years the star must be clearly down (by a tenth or more) by early January 2027, so this resolves itself within weeks.
3. A spectrum: two sets of lines, and near closest approach a split of over 100 km/s.

This would make a rare laboratory: two giants whose sizes and masses can be measured directly, on an orbit that brings their centres to about 160 to 260 solar radii of each other, 5 to 7 times the radius of either star (periods of 8 to 13 years, 3 to 5 solar masses in all). Tides there should be strong, which makes the survival of so stretched an orbit interesting in itself.

## Checked and thrown out
- WISE, MJD 58510.97: one point 0.49 mag faint, which would have fitted a fast eclipse with a 5.9 year period. False: the point 1.6 hours before is normal, and the faint one sits 1.9 arcsec off the star.
