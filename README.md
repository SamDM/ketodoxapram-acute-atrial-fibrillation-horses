# Acute atrial fibrillation in horses — statistical analysis

This repository supports a study on **acute atrial fibrillation (AF) in horses** and
its treatment with **ketodoxapram**, the investigational drug under evaluation.

The study itself is led by Lize-Maria Verhaeghe, and is by far the larger part
of the work; this repository covers only the supporting statistical analysis.

- __Lize-Maria Verhaeghe__ ([0009-0008-3462-0749](https://orcid.org/0009-0008-3462-0749))
  - Position: predoctoral fellow, Faculty of Veterinary Medicine, Ghent University.
  - Contribution: design, execution, and clinical interpretation.
- __Sam De Meyer__ ([0000-0003-0152-4829](https://orcid.org/0000-0003-0152-4829))
  - Position: postdoctoral researcher, VIB–UGent Center for Plant Systems Biology.
  - Contribution: the data processing and statistical modelling (this repository).

The analysis is split into two largely independent parts, each with its own report:

1. **Time-series analysis** of physiological variables before and after treatment
   ([`2_timeseries_analysis.Rmd`](2_timeseries_analysis.Rmd)).
2. **AERP analysis** of the atrial effective refractory period
   ([`3_AERP_analysis.Rmd`](3_AERP_analysis.Rmd)).

This document describes the **research questions, the experimental setup, and how
the data were collected**. It deliberately contains **no results**; those live in
the rendered HTML reports and the `output_data/` directory.

---

## 1. Background

Atrial fibrillation is a cardiac arrhythmia in which the atria lose their
coordinated rhythm. In this study, AF is induced in horses so that the effect of a
candidate drug, **ketodoxapram**, on the fibrillating heart can be measured, and so
that the electrical properties of the heart can be characterised before and after an
AF episode.

Two distinct kinds of measurement are central to the study, and it is important not
to confuse them:

- **AFCL — atrial fibrillation cycle length** (ms). Measured **during AF**. It
  reflects how fast the atria are fibrillating; it is one of the physiological
  variables tracked over time in part 1.
- **AERP — atrial effective refractory period** (ms). Measured **in sinus rhythm**
  (i.e. on a normally-beating heart), by electrical pacing, *before* any drug is
  given and before the pacemaker is activated to induce AF. It is the subject of
  part 2.

In short: AFCL is a property of the heart *while it is in AF*; AERP is a property of
the heart *while it is in normal rhythm*.

---

## 2. Experimental design

The study uses a **randomized cross-over design** with a **14-day (minimum)
washout** period. **Six horses** take part:

> Bagada · Ilon · Costa · Lancel · Max Frisco · Newt

Each horse is studied across **two treatment periods**. In each period the horse
receives one of two treatments:

- **Treatment B — ketodoxapram**: the active drug under investigation.
- **Treatment A — placebo**: the carrier solution only (ethanol diluted in
  physiological/saline solution, i.e. identical to the drug vehicle but without the
  active ingredient).

The order in which a horse receives A and B is **randomized**, so that not every
horse receives the active drug first. Because it is a cross-over design, each horse
is re-induced into AF before its second period: after a treatment, the horse is
returned to a healthy rhythm (if it did not convert on the study drug, a separate
rescue medication is used), then rested for at least 14 days, then made AF again for
the next period. The intention is that, apart from the treatment itself, the two
periods should be as comparable as possible.

Within a single treatment session, a horse may receive **several doses** of its
assigned treatment over a span of a few hours, with physiological measurements taken
around each dose.

> **Note on dosing:** by agreement with the study team, the 3rd and 4th
> ketodoxapram doses of **Max Frisco** and **Newt** are dropped from the analysis so
> that every horse contributes exactly two administrations, and the time-series
> figures are truncated at 20 minutes post-dose.

### 2.1 Timeline of events per horse

The table below lays out, for each horse, the chronological sequence of events across
both periods. Two kinds of event are interleaved by date:

- **AERP measurement timeslots** — recorded in sinus rhythm, *before* any drug is given
  (the three timeslots per period; part 2).
- **Dose events** — when the assigned treatment was administered (the schedule of part 1).

The treatment of each period was reconciled between the two datasets: ordering the doses
within each horse gives a consistent mapping (**treatment A = placebo, treatment B =
ketodoxapram**) with no contradictions. **Conversion** is shown on the dose row, since it is
the outcome of administering the drug.

| Horse | Date | AERP period | Timeslot | Dose given | Converted |
|-------|------|:-----------:|:--------:|------------|:---------:|
| Bagada | 2023-04-04 | 1 | 1 |  |  |
|  | 2023-04-05 | 1 | 2 |  |  |
|  | 2023-04-06 | 1 | 3 |  |  |
|  | 2023-06-21 | 1 |  | placebo | No |
|  | 2023-07-12 | 2 | 1 |  |  |
|  | 2023-07-13 | 2 | 2 |  |  |
|  | 2023-07-14 | 2 | 3 |  |  |
|  | 2023-07-31 | 2 |  | ketodoxapram | Yes |
| Ilon | 2023-04-04 | 1 | 1 |  |  |
|  | 2023-04-05 | 1 | 2 |  |  |
|  | 2023-04-06 | 1 | 3 |  |  |
|  | 2023-06-14 | 1 |  | ketodoxapram | Yes |
|  | 2023-07-10 | 2 | 1 |  |  |
|  | 2023-07-12 | 2 | 2 |  |  |
|  | 2023-07-13 | 2 | 3 |  |  |
|  | 2023-08-05 | 2 |  | placebo | No |
| Costa | 2023-04-04 | 1 | 1 |  |  |
|  | 2023-04-05 | 1 | 2 |  |  |
|  | 2023-04-06 | 1 | 3 |  |  |
|  | 2023-04-24 | 1 |  | ketodoxapram | Yes |
|  | 2023-06-23 | 2 | 1 |  |  |
|  | 2023-06-23 | 2 | 2 |  |  |
|  | 2023-06-24 | 2 | 3 |  |  |
| Lancel | 2024-01-17 | 1 | 1 |  |  |
|  | 2024-01-18 | 1 | 2 |  |  |
|  | 2024-01-19 | 1 | 3 |  |  |
|  | 2024-02-08 | 1 |  | ketodoxapram | Yes |
|  | 2024-03-14 | 2 | 1 |  |  |
|  | 2024-03-15 | 2 | 2 |  |  |
|  | 2024-03-18 | 2 | 3 |  |  |
|  | 2024-04-08 | 2 |  | placebo | No |
| Max Frisco | 2024-01-04 | 1 | 1 |  |  |
|  | 2024-01-05 | 1 | 2 |  |  |
|  | 2024-01-08 | 1 | 3 |  |  |
|  | 2024-01-18 | 1 |  | placebo | No |
|  | 2024-02-09 | 2 | 1 |  |  |
|  | 2024-02-09 | 2 | 2 |  |  |
|  | 2024-02-10 | 2 | 3 |  |  |
|  | 2024-02-22 | 2 |  | ketodoxapram | No |
| Newt | 2024-01-04 | 1 | 1 |  |  |
|  | 2024-01-05 | 1 | 2 |  |  |
|  | 2024-01-08 | 1 | 3 |  |  |
|  | 2024-02-15 | 1 |  | ketodoxapram | No |
|  | 2024-03-14 | 2 | 1 |  |  |
|  | 2024-03-15 | 2 | 2 |  |  |
|  | 2024-03-18 | 2 | 3 |  |  |
|  | 2024-03-29 | 2 |  | placebo | No |

Two points to note from the timeline:

- **Costa** has no dose event in period 2: his conversion status there was not measured, so
  that period contributes AERP measurements only.
- Newt's period-1 AERP dates were entered as **2014** in the raw spreadsheet (an obvious
  typo for 2024) and are shown here corrected; the year is not used in any analysis.

---

## 3. Part 1 — Time-series analysis of physiological variables

### 3.1 Research questions

For each measured physiological variable, the analysis asks three questions:

1. **What is the effect of treatment A (placebo) compared to baseline?**
2. **What is the effect of treatment B (ketodoxapram) compared to baseline?**
3. **What is the effect of treatment B compared to treatment A?**

In addition, each question is asked at **two time scales**:

- a **sustained** effect over the post-treatment window (up to ~20 minutes), and
- a **short-term, transient effect** in the first few minutes immediately after a
  dose. This transient is referred to throughout as the **"shock"** effect — a brief
  spike that quickly subsides, plausibly a stress/handling reaction to the injection
  rather than a pharmacological effect. It is defined as roughly the **first three
  minutes** after a dose (operationally, 60–240 s after injection).

### 3.2 Variables measured

The following seven variables are analysed, because for each of them a **time series
is available around every treatment** (baseline measurements before the dose, then
repeated measurements afterwards). The column names below are the original (Dutch)
labels used in the data:

| Variable      | Meaning                                            |
|---------------|----------------------------------------------------|
| `AFCL  (ms)`  | Atrial fibrillation cycle length                   |
| `Syst BP`     | Systolic (non-invasive) blood pressure             |
| `Dias BP`     | Diastolic (non-invasive) blood pressure            |
| `MAP`         | Mean arterial pressure                             |
| `PP`          | Pulse pressure (systolic minus diastolic)          |
| `Adem freq`   | Respiratory rate (breaths/min)                     |
| `Hart freq`   | Heart rate (beats/min)                             |

### 3.3 How the data were collected

- For each horse and each treatment period, a series of measurements is recorded
  with **exact timestamps**, spanning a baseline phase (approximately ten
  measurements before the first dose) and a post-treatment phase out to roughly
  20 minutes after each dose.
- Each row of the raw table records the time, which product (A or B) was given, the
  timing of each dose, and the values of the physiological variables at that moment.
- Blood pressure, respiratory rate and heart rate are obtained non-invasively; AFCL
  is read from the atrial electrogram during AF.
- Because measurements are taken close together in time, consecutive measurements
  within a horse are strongly correlated; this temporal structure is an explicit
  feature of the modelling rather than an afterthought.

A few **data-quality corrections** were agreed with the study team during the
collaboration (e.g. transcription typos in individual measurements were corrected
against the original handwritten records). These are documented in the analysis
code.

---

## 4. Part 2 — AERP (atrial effective refractory period) analysis

### 4.1 Research questions

The AERP analysis addresses three questions:

1. **Is there a per-horse difference between period 1 and period 2?**
   - **Period 1** is the horse's *first* study period, when it had **never had AF
     before** — i.e. a presumed healthy myocardium.
   - **Period 2** is a later period, *after* the horse has already gone through an
     induced-AF episode (and been cured).
   - The clinical rationale: horses that have had AF may develop structural changes
     (e.g. fibrosis), and AF itself tends to shorten the AERP. After conversion back
     to sinus rhythm, the myocardium should recover and the AERP should normalise.
     The question is therefore really: **did the AERP fully recover, or was the rest
     period between periods not long enough** — was period-2 AERP still influenced by
     the earlier AF episode?

2. **Is there a within-horse difference between the two leads (atrial vs.
   ventricular)?**
   - The two pacemaker leads are both placed atrially in all horses. In five horses
     the leads sit **far apart**; in one horse (**Bagada**) they sit **adjacent** to
     each other.
   - Because the myocardium is electrically heterogeneous, **different AERP values
     are possible at different locations of the same heart at the same moment**, so
     the lead position may matter.

3. **Is there a relationship between AERP and the success of conversion after
   ketodoxapram?**
   - **Conversion** means the horse returns to normal sinus rhythm.
   - The clinical hypothesis is that horses with a **shorter AERP** go into AF more
     readily, while horses with a **longer AERP** are **easier to convert** back to
     normal rhythm.
   - For this question, what matters is primarily **whether** a horse converted
     (relative to its own typical AERP), not the specific period or lead at which a
     given AERP value was recorded. Note that no horse converted on placebo, so
     conversion is effectively conversion on ketodoxapram.

### 4.2 What AERP is and how it is measured

The **atrial effective refractory period** is the time a heart-muscle cell needs
before it can be re-activated — effectively, the shortest interval at which the
tissue will still respond to a stimulus. It is measured by **electrical pacing**:

- The heart is paced at a fixed base rate, the **S1S1 cycle length**. A shorter
  S1S1 means faster pacing (e.g. an S1S1 of 800 ms corresponds to ~75 bpm).
- A premature stimulus (**S1S2**) is then introduced at progressively shorter
  coupling intervals until the tissue no longer responds. The **AERP** is recorded
  as the **longest interval without capture** — the longest S1S2 coupling at which
  the stimulus fails to trigger activation.
- As a general rule, **the faster the pacing (shorter S1S1), the shorter the AERP**.

Crucially, AERP is **always measured in sinus rhythm**, *before* the pacemaker is
activated to induce AF and *before* any drug is administered.

The protocol measures AERP at **three S1S1 cycle lengths — 330, 500 and 800 ms** —
in two lead positions, across two periods, and repeated over three measurement
timeslots per horse (see below).

### 4.3 How the data were collected

- **Timeslots / repeats.** To obtain a reliable AERP estimate, the full pacing
  protocol is repeated across **three measurement timeslots** per horse. These
  timeslots are not always on different calendar days — for some horses two of the
  three fall on the same day (morning and afternoon). The key point is that there
  are three measurements at distinct times. *(In the raw spreadsheet this repeat
  index appears under the column headed "Dag"; it denotes the measurement timeslot,
  not strictly the calendar day.)*
- **Conditions per measurement.** Within each timeslot, AERP is measured at each of
  the three S1S1 cycle lengths (330/500/800 ms), in each lead (atrial and
  ventricular), in each of the two periods.
- **The AERP value used.** The analysis uses the **"longest interval without
  capture"** column as the AERP. A separate raw column related to the pacing setup is
  not used.
- **Conversion status.** Whether each horse converted is recorded per period, along
  with whether it converted in either period. For one horse (Costa, period 2) the
  conversion status was not measured.

---

## 5. Repository contents

| Path | Description |
|------|-------------|
| [`input_data/timeseries_data.tsv`](input_data/) | Raw physiological time-series measurements with timestamps, dose timing, and treatment (A/B) per horse. |
| [`input_data/AERP_data.tsv`](input_data/) | Raw AERP measurements: per horse, period, timeslot, lead, S1S1 cycle length, plus conversion status. |
| [`1_sanitize_data.R`](1_sanitize_data.R) | Shared data-cleaning helpers: parses timestamps, assigns treatment (A/B) and dose timing in a consistent format. |
| [`2_timeseries_analysis.R`](2_timeseries_analysis.R) / [`.Rmd`](2_timeseries_analysis.Rmd) | Time-series modelling functions and the rendered report (part 1). |
| [`3_AERP_analysis.R`](3_AERP_analysis.R) / [`.Rmd`](3_AERP_analysis.Rmd) | AERP modelling functions and the rendered report (part 2). |
| [`4_event_timeline.R`](4_event_timeline.R) | Builds the per-horse event timeline (section 2.1) by interleaving AERP timeslots with the part-1 dose schedule; prints it as a markdown table. |
| [`output_data/`](output_data/) | Cleaned data tables and figures produced by the reports. |

The two `.Rmd` files render to standalone HTML reports
(`2_timeseries_analysis.html`, `3_AERP_analysis.html`) that contain the full method
descriptions, model specifications, and results. The HTML reports and the R source
are intended to be publishable as supplementary material, so that the full modelling
details are publicly inspectable.
