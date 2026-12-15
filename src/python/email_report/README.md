# Monthly annotation email reports

`send_email.py` generates one CSV annotation report per configured project and
sends each report by email as an attachment. It is intended to be run after the
Genebuild metadata FastAPI backend is available locally.

## Prerequisites

- Python 3.9 or later
- The metadata API running at `http://127.0.0.1:8000`
- An SMTP server reachable from the machine running the script
- `requests` and `pandas` installed in the Python environment
- A populated `project_email_list.json`

The API endpoint used by the script is:

```text
POST http://127.0.0.1:8000/api/annotations/annotations/filter
```

The backend can be started from the repository root with:

```bash
uvicorn metadata_app.backend.app.main:app --reload
```

Install the repository dependencies, or install the two direct runtime
dependencies if using a minimal environment:

```bash
pip install -e .
```

## Project configuration

The script always reads `project_email_list.json` from this directory. Each
entry must contain a display label, one or more recipients, and either a
BioProject ID or a project/group name:

```json
{
  "DToL": {
    "label": "Darwin Tree of Life",
    "email": ["recipient@example.org"],
    "id": "PRJEB40665"
  },
  "LACA": {
    "label": "Livestock And Companion Animals",
    "email": "recipient@example.org",
    "id": "LACA"
  }
}
```

`email` may be either a string or a list of strings. The checked-in
`project_email_list.json` is a placeholder and must be filled in before a real
run. `project_email_list_full.json` contains the available project definitions
with empty recipient fields and can be used as a starting point.

IDs matching `PRJ[A-Z]{2}\d+` are sent to the API as `bioproject_id`; all other
IDs are sent as `group_name`.

## Running the report

Provide a base directory for generated CSV files and logs:

```bash
python src/python/email_report/send_email.py \
  --base_folder /path/to/email-report-output
```

The short option is also available:

```bash
python src/python/email_report/send_email.py -bf /path/to/email-report-output
```

The sender, API URL, SMTP host, SMTP port, and email body are currently defined
as constants in `send_email.py`:

| Setting | Current value |
| --- | --- |
| Sender | `genebuild-metadata@ebi.ac.uk` |
| SMTP host | `localhost` |
| SMTP port | `25` |
| API base URL | `http://127.0.0.1:8000` |

Change these values in the script when the deployment uses a different API or
mail relay. The current implementation does not provide command-line options
or environment-variable overrides for them, and it does not configure SMTP
TLS or authentication.

## Generated files

Under the supplied base directory, the script creates:

```text
<base_folder>/
├── csv_reports/
│   └── <project_key>_<YYYY_MM>.csv
└── logs/
    └── email_report_<YYYYMMDD_HHMMSS>.log
```

Each CSV is built from the API's `anno_wide` result. It excludes rows whose
status is `archive` or `delete`, normalises several statuses to the values used
in the email report, sorts rows by status, and includes:

- project and assembly identifiers (`associated_project`, `gca`)
- scientific and common names
- `taxon_id`
- release and annotation-version fields
- annotation status
- assembly and protein BUSCO values and lineages
- number of protein-coding genes
- any columns beginning with `genebuild.` (with the prefix removed)

The generated column names include `latest_assembly_version_annotated`,
`number_of_protein_coding_genes`, and `status`.

## Email behavior

Each project receives a separate email with subject:

```text
Monthly annotation report: <project label>
```

The corresponding CSV is attached to the message. A failure sending one
project is logged and does not stop the script from attempting the remaining
projects. API failures, missing expected response fields, invalid project
configuration, or malformed CSV input can still terminate the run.

The email body explains the report statuses and directs questions to the
Genebuild team. Update that text in `send_email.py` when the status vocabulary
or recipient guidance changes.

## Troubleshooting

- **Connection refused to `127.0.0.1:8000`:** start the metadata FastAPI
  backend or update `api_base_url` in `create_report_csv`.
- **Config file not found:** run the command from any directory, but ensure
  `project_email_list.json` exists beside `send_email.py`.
- **No email delivered:** verify that the configured SMTP relay is reachable
  on port 25 and accepts the configured sender.
- **Unexpected or empty report:** check the API response and the project ID;
  BioProject IDs and group names are sent using different request fields.
- **Run history:** inspect the timestamped log in `<base_folder>/logs` and the
  generated CSVs in `<base_folder>/csv_reports`.

This utility sends real email when pointed at a working SMTP relay. Test with a
small configuration and test recipients before enabling it for the full project
list.
