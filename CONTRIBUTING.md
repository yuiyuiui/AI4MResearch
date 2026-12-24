# Maintaining AI4MResearch

Keep one public record in `papers/<slug>/record.json`. The folder name is the permanent address. Use a descriptive slug even when the problem has a catalogue number. The build uses Python 3.10 or later and the standard library.

## Add one paper

Prepare a small JSON file outside the repository. Use the principal research model. The question should work as a standalone search query. Include standard names, spelling variants, methods or a quantitative target in the keyword list. Use the precise title and abstract of the released manuscript.

```json
{
  "slug": "permanent-descriptive-name",
  "title": "Paper title",
  "area": "Numerical analysis and approximation",
  "model": "Research model",
  "question": "What precise problem does the paper answer?",
  "keywords": ["Original problem name", "Method", "Alternative phrasing"],
  "abstract": "Full abstract in plain text."
}
```

```sh
python3 -B tools/add.py /path/to/metadata.json /path/to/paper.pdf --tex /path/to/main.tex
python3 -B tools/build.py --check
```

The command copies only the named files and generates the index, pages, README files, BibTeX and sitemap. Omit `--tex` if the source is unavailable. Place any additional released TeX inputs and computational material under `source/`, preserving their relative paths. Include only material cleared for public release. Use `note` and `qualification` for material limitations.

The default first date is today in UTC+8, for a same-day release. Check it against the actual first public event. A delay across midnight or an earlier public version calls for an adjustment. For a previously released paper, replace the first history entry with its date, description and public evidence. Preserve earlier versions with fixed URLs and distinguish extensions by date. A SHA-256 identifies the bytes. The public event supplies the time. Git author dates alone do not establish first disclosure.

## Status rules

Edit only the relevant paper in `papers/<slug>/record.json`. Each platform has one status value. The website and README use its exact spelling. The homepage shows the first applicable row in this table for **each paper**.

| Priority | Source | Status | Where to edit |
| --- | --- | --- | --- |
| 1 | Journal | `Submitted`, `Under Review`, `Accepted`, `Published` | `journal.status` |
| 2 | Public preprint server | `Preprint` | A dated or undated entry in `listings` |
| 3 | First open problem platform | `<platform>-Submitted`, `<platform>-Solved`, `<platform>-Partial` | `aim.status` for AIM, otherwise one entry in `listings` |
| 4 | This site alone | `Posted` | Automatic when none of the above apply |

Keep the other records and their evidence when a higher priority applies. The catalogue README and paper pages retain those details. Do not maintain a separate summary status. For [AIM 140](papers/global-cubic-heat-null-control/record.json), Hexagon makes the main status `Preprint` while the open PR remains `AIM-Submitted`.

Keep mathematical qualifications independent of publication. [AIM 351](papers/navier-stokes-vanishing-initial-component/record.json) keeps its `Conditional` label and scope note even after publication. For a multipart problem such as [AIM 541](papers/low-degree-relaxed-minimal-deformation/record.json), update only the affected paper. Each part keeps its own date, model and status.

## Record an open problem submission

Use only the **first platform to which you submitted the problem**. Keep that platform for every part. Other catalogues may copy the entry or synchronize decisions. Ignore those copies, including their identifiers and status changes. Update the original entry only when the original platform changes its decision. This rule applies to problem catalogues only. Record preprints and journals separately.

For a new AIM report, publish the paper here first. Check that the public paper page and its downloads serve the intended version. Follow the [AIM reporting guide](https://github.com/MColbrook/AIM/blob/main/CONTRIBUTING.md#reporting-a-resolution) and use the permanent paper page as the proof link in one Issue. After verifying the report, update the same record. Keep the original release date and files.

The `aim` object contains the zero-padded `id`, fixed `statement` URL, ISO 8601 `opened` timestamp and `status` of `AIM-Submitted`. Use exactly one numeric report identifier, `issue` for an Issue or `pr` for an existing pull request. Preserve previous submissions when adding older papers. Rebuild and check the live report link. When AIM records a decision, add the fixed `listing` URL and `merged` timestamp and change the same field to `AIM-Solved` or `AIM-Partial`. See [an example with a decision](papers/sharp-local-elliptic-widths/record.json).

For a different first platform, add one entry to `listings`. Use the exact `name` as the status prefix. Quote the problem number to preserve leading zeros. Omit `id` when the platform has no problem number.

```json
{
  "listings": [
    {"name": "Example Archive", "id": "0140", "status": "Example Archive-Submitted", "url": "https://example.org/problems/0140"}
  ]
}
```

Searching for `140` finds every problem numbered `140` or `0140` across platforms. `Example Archive 140` narrows the search to that platform. Each problem appears once, even when several papers match. Keep dates and PR numbers out of the problem number field.

## Record a public preprint

Once a preprint server makes the manuscript public, verify the title, author and version on its landing page. Add a `Preprint` entry to the existing paper's `listings` in `record.json`. A pending or unsuccessful upload does not establish a public listing. Posting a preprint does not establish acceptance, peer review or a solution decision.

Use the server's versioned identifier and permanent landing page. Include `posted` only when the platform supplies an exact publication time. Use ISO 8601 in UTC ending in `Z`. The following example comes from [AIM 140](papers/global-cubic-heat-null-control/record.json).

```json
{
  "name": "Hexagon",
  "id": "2612.06109v1",
  "status": "Preprint",
  "url": "https://hexagonmath.org/2612.06109v1",
  "posted": "2026-12-22T17:53:58.274Z"
}
```

For the same manuscript, keep the original first public date, PDF, citation and manuscript history. A dated listing automatically appears in the public timeline in UTC+8. Do not duplicate it in `history` or create a second paper. Preserve earlier version links when adding a new release. [Rebuild and check the site](#rebuild-and-check-the-site).

## Record a journal update

Use one `journal` object for the current submission. Update `status` only when confirmed. Include `name` and `url` only if public. Never include private submission links, editorial messages or reviewer details.

```json
{
  "journal": {"status": "Under Review"}
}
```

If a submission ends without acceptance, remove the inactive `journal` object. The next applicable status appears automatically. Keep the original first public date and the evidence for previous public versions.

## Update a manuscript

For a new edition, preserve the old version's permalink, replace the released files and append a `history` entry with `date`, `change`, and the public `url` when available. A complete formalization uses a `lean/` package and the final theorem name in `lean`. For a multipart problem, keep the shared record and set a unique `part` folder name for each paper.

### Record a Lean proof

When releasing a Lean proof separately, append a new `history` entry like [AIM 255](papers/localized-navier-stokes-global-null-control/record.json). Set `artifact` to `lean`, link `url` to the original `.lean` source at its fixed commit and use the SHA-256 of that source. Preserve the manuscript entry and its PDF hash. The site generates a raw source link for GitHub files too large to preview.

Check the published file itself. Download the raw source from the pinned revision and compare its bytes with `lean/Solution.lean`. Verify both timeline links after deployment. The offline build checks the latest PDF and Lean hashes separately.

## Rebuild and check the site

```sh
python3 -B tools/build.py
python3 -B tools/build.py --check
```

When changing record rules, run `python3 -B -m unittest discover -s tools` as well.

Review the changed paths and open the paper page before committing. Publish the record, its released files and generated changes together. GitHub Pages serves the root of `main`. No downstream submission or messaging is performed by these commands.
