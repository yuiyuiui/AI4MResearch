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

## Update a paper or add a listing

Edit the existing record and run the two commands below. No external listing is required. To link an AIM submission, add an optional `aim` object to the relevant item in `papers`. Use its zero-padded `id`, fixed `statement` URL, numeric `pr`, ISO 8601 `opened` timestamp and `status` of `Submitted`. Once AIM records a decision, add the fixed `listing` URL and `merged` timestamp and change the status to `Solved` or `Partial` as appropriate.

For any other platform, add an entry to the paper's `listings` array. Use the platform name alone in `name` and its problem number in `id`. Quote the number to preserve leading zeros. Omit `id` if the platform has no problem number. You can also supply `listings` in the metadata for a new paper.

```json
{
  "listings": [
    {"name": "Example Archive", "id": "0140", "status": "Listed", "url": "https://example.org/problems/0140"}
  ]
}
```

Searching for `140` finds every problem numbered `140` or `0140` across platforms. `Example Archive 140` narrows the search to that platform. Each problem appears once, even when several papers or listings match. Keep submissions, dates and PR numbers out of the problem number field.

For a new edition, preserve the old version's permalink, replace the released files and append a `history` entry with `date`, `change`, and the public `url` when available. A complete formalization uses a `lean/` package and the final theorem name in `lean`. For a multipart problem, keep the shared record and set a unique `part` folder name for each paper.

```sh
python3 -B tools/build.py
python3 -B tools/build.py --check
```

Review the changed paths and open the paper page before committing. Publish the record, its released files and generated changes together. GitHub Pages serves the root of `main`. No downstream submission or messaging is performed by these commands.
