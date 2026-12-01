"""
update_annotation_status.py

This script synchronizes the genebuild status of genome assemblies between the
Ensembl production database and the genebuild registry. It compares the registry
entries against the current production status, identifies discrepancies in status
or release date, and updates the registry accordingly.

Key Features:
- Fetches current genebuild statuses from the registry.
- Compares against production database statuses.
- Updates registry entries where the status or release date has changed.
- Supports a test mode to preview changes without applying them.

Modules:
- get_genebuild_status: Retrieves genebuild status entries from the registry.
- get_status_updates: Determines which entries require updates.
- update_genebuild_status: Applies updates to the registry.
- main: Orchestrates the workflow with optional and test mode.

Usage:
    python update_genebuild_status.py -p <MYSQL_PASSWORD> [options]

Arguments:
    -p, --password        MySQL password for the write user.
    -t, --test            Run in test mode (no database updates applied).

Example:
    # Run in test mode
    python update_genebuild_status.py -p mypassword -t

    # Apply updates from production to registry
    python update_genebuild_status.py -p mypassword

Dependencies:
    - pandas
    - pymysql
    - helper (module with mysql_fetch_data function)
    - production_check (module with check_status_production_db function)
    - logger_settings (module with get_logger function)

Notes:
- Requires network access to the Ensembl MySQL production servers.
- Outputs a 'faulty_status.csv' file for assemblies with faulty production status.
- Release dates are normalized and updated only when discrepancies are detected.
"""

import argparse

import pandas as pd
import pymysql
from helper import (
    MySQLConfig,
    add_mysql_arguments,
    mysql_config_from_args,
    mysql_fetch_data,
)
from logger_settings import configure_log_file, get_logger
from missing_method import add_missing_methods
from production_check import check_status_production_db

logger = get_logger(__name__)


def get_genebuild_status(db: MySQLConfig) -> dict:
    """
    Fetch genebuild status from the registry excluding 'archive' and 'live'.


    Returns:
        dict or None: First row of results as a dictionary, or None if no results.
    """
    try:
        registry_query = """
            SELECT
                gca_accession,
                genebuild_status_id,
                gb_status,
                genebuild_version,
                annotation_method,
                last_genebuild_update,
                date_status_update,
                release_type,
                release_date
            FROM genebuild_status
        """

        gb_status = mysql_fetch_data(
            registry_query,
            host=db.host,
            user=db.user,
            port=db.port,
            database=db.database,
            password="",
        )

        logger.info(f"Found {len(gb_status)} entries in genebuild_status table.")
        gb_status = pd.DataFrame(gb_status)
        return gb_status

    except pymysql.Error as err:
        logger.error("MySQL error: %s", err)
        raise


def get_status_updates(merged_df: pd.DataFrame) -> pd.DataFrame:
    """
    Determine which GCAs need their genebuild status or release date updated.
    """
    df = merged_df.copy()
    logger.info(f"Starting status update check on {len(df)} rows.")

    # Normalisation
    logger.info("Normalising status strings and dates.")
    df["gb_status"] = df["gb_status"].astype(str).str.strip().str.lower()
    df["status"] = df["status"].astype(str).str.strip().str.capitalize()

    df["release_date_registry"] = pd.to_datetime(df.get("release_date_registry", pd.NaT), errors="coerce")
    df["release_date_production"] = pd.to_datetime(df.get("release_date_production", pd.NaT), errors="coerce")
    df["last_genebuild_update_registry"] = pd.to_datetime(
        df.get("last_genebuild_update_registry", pd.NaT), errors="coerce"
    )
    df["last_genebuild_update_production"] = pd.to_datetime(
        df.get("last_genebuild_update_production", pd.NaT), errors="coerce"
    )
    df["date_status_update"] = pd.to_datetime(df.get("date_status_update", pd.NaT), errors="coerce")
    df["release_id"] = pd.to_numeric(
        df.get("release_id", pd.Series(pd.NA, index=df.index)),
        errors="coerce",
    )
    df["is_current_release"] = (
        pd.to_numeric(
            df.get("is_current_release", pd.Series(0, index=df.index)),
            errors="coerce",
        )
        .fillna(0)
        .astype(int)
    )

    df["gb_status_new"] = df["gb_status"]
    df["release_date_new"] = df["release_date_registry"]
    df["last_genebuild_update_new"] = df["last_genebuild_update_registry"]
    df["genebuild_version_new"] = df["genebuild_version"]
    df["date_status_update_new"] = df["date_status_update"]
    df["release_type_new"] = df["release_type"]

    # 1. Faulty or suppressed entries → mark as faulty or suppressed in the registry
    condition_faulty = df["status"] == "Faulty"
    logger.info(f"Faulty updates: {condition_faulty.sum()}")
    df.loc[condition_faulty, "gb_status_new"] = "faulty"
    df.loc[condition_faulty, "date_status_update_new"] = pd.Timestamp.today().normalize()

    condition_suppressed = df["suppressed"] == 1
    logger.info(f"Suppressed: {condition_suppressed.sum()}")
    df.loc[condition_suppressed, "gb_status_new"] = "suppressed"
    df.loc[condition_suppressed, "date_status_update_new"] = pd.Timestamp.today().normalize()

    # 2. Production Released in current release -> coming_soon, older release -> live
    current_release_ids = df.loc[df["is_current_release"] == 1, "release_id"].dropna()
    current_release_id = current_release_ids.max() if not current_release_ids.empty else pd.NA
    older_release = pd.Series(False, index=df.index)
    if pd.notna(current_release_id):
        older_release = df["release_id"].lt(current_release_id)
    else:
        logger.warning(
            "No current release_id found in production data; live updates by older release will be skipped."
        )

    condition_current_release = (df["status"] == "Released") & (df["is_current_release"] == 1)
    condition_current_release_status = condition_current_release & (df["gb_status"] != "coming_soon")
    logger.info(f"Released current-release -> coming_soon updates: {condition_current_release_status.sum()}")
    df.loc[condition_current_release_status, "gb_status_new"] = "coming_soon"
    df.loc[condition_current_release, "release_date_new"] = df.loc[
        condition_current_release, "release_date_production"
    ]
    df.loc[condition_current_release_status, "date_status_update_new"] = pd.Timestamp.today().normalize()
    df.loc[condition_current_release, "release_type_new"] = "beta"

    condition_older_release = (df["status"] == "Released") & older_release
    condition_older_release_status = condition_older_release & (df["gb_status"] != "live")
    logger.info(f"Released older-release -> live updates: {condition_older_release_status.sum()}")
    df.loc[condition_older_release_status, "gb_status_new"] = "live"
    df.loc[condition_older_release, "release_date_new"] = df.loc[
        condition_older_release, "release_date_production"
    ]
    df.loc[condition_older_release_status, "date_status_update_new"] = pd.Timestamp.today().normalize()
    df.loc[condition_older_release, "release_type_new"] = "beta"

    # 3. Live but missing release_date
    condition_missing_date = (
        (df["gb_status"] == "live")
        & df["release_date_registry"].isna()
        & df["release_date_production"].notna()
    )
    logger.info(f"Missing release_date to fill: {condition_missing_date.sum()}")
    df.loc[condition_missing_date, "release_date_new"] = df.loc[
        condition_missing_date, "release_date_production"
    ]
    df.loc[condition_missing_date, "release_type_new"] = "beta"

    # 4. Live but release_date mismatch
    condition_mismatch_date = (
        (df["gb_status"] == "live")
        & df["release_date_registry"].notna()
        & df["release_date_production"].notna()
        & (df["release_date_registry"] != df["release_date_production"])
    )
    logger.info(f"Release_date mismatches: {condition_mismatch_date.sum()}")
    df.loc[condition_mismatch_date, "release_date_new"] = df.loc[
        condition_mismatch_date, "release_date_production"
    ]

    # 5. Processing/Submitted -> handed_over
    condition_handed_over = df["status"].isin(["Processed", "Processing", "Submitted"]) & (
        df["gb_status"] != "handed_over"
    )
    logger.info(f"Handed_over updates: {condition_handed_over.sum()}")
    df.loc[condition_handed_over, "gb_status_new"] = "handed_over"
    df.loc[condition_handed_over, "date_status_update_new"] = pd.Timestamp.today().normalize()

    # 6-7. last_genebuild_update corrections for live and handed_over rows
    condition_missing_update = (
        df["gb_status_new"].isin(["live", "handed_over"])
        & df["last_genebuild_update_registry"].isna()
        & df["last_genebuild_update_production"].notna()
    )
    logger.info(f"Missing last_genebuild_update to fill: {condition_missing_update.sum()}")
    df.loc[condition_missing_update, "last_genebuild_update_new"] = df.loc[
        condition_missing_update, "last_genebuild_update_production"
    ]

    condition_mismatch_update = (
        df["gb_status_new"].isin(["live", "handed_over"])
        & df["last_genebuild_update_registry"].notna()
        & df["last_genebuild_update_production"].notna()
        & (df["last_genebuild_update_registry"] != df["last_genebuild_update_production"])
    )
    logger.info(f"last_genebuild_update mismatches: {condition_mismatch_update.sum()}")
    df.loc[condition_mismatch_update, "last_genebuild_update_new"] = df.loc[
        condition_mismatch_update, "last_genebuild_update_production"
    ]

    # 8. Live but missing genebuild_version
    condition_missing_genebuild_version = (
        (df["gb_status_new"] == "live") & df["genebuild_version"].isna() & df["gb_v_production"].notna()
    )
    logger.info(f"Missing genebuild_version to fill: {condition_missing_genebuild_version.sum()}")
    df.loc[condition_missing_genebuild_version, "genebuild_version_new"] = df.loc[
        condition_missing_genebuild_version, "gb_v_production"
    ]

    # ---- Determine changes ----
    status_changed = df["gb_status"] != df["gb_status_new"]
    release_changed = ~(
        (df["release_date_new"].isna() & df["release_date_registry"].isna())
        | (df["release_date_new"] == df["release_date_registry"])
    )
    update_changed = ~(
        (df["last_genebuild_update_new"].isna() & df["last_genebuild_update_registry"].isna())
        | (df["last_genebuild_update_new"] == df["last_genebuild_update_registry"])
    )
    update_version = ~(
        (df["genebuild_version_new"].isna() & df["genebuild_version"].isna())
        | (df["genebuild_version_new"] == df["genebuild_version"])
    )

    updated_df = df[status_changed | release_changed | update_changed | update_version].copy()
    logger.info(f"Total rows requiring updates: {len(updated_df)}")

    updated_df = updated_df[
        [
            "genebuild_status_id",
            "gb_status_new",
            "release_date_new",
            "last_genebuild_update_new",
            "annotation_method",
            "annotation_source",
            "date_status_update_new",
            "genebuild_version_new",
            "release_type_new",
        ]
    ]

    return updated_df


def update_genebuild_status(updated_df: pd.DataFrame, db: MySQLConfig) -> None:
    """
    Update the genebuild_status table with new statuses, dates info.
    Logs a summary of which columns were updated.

    Args:
        updated_df (pd.DataFrame): DataFrame with columns:
            - genebuild_status_id
            - gb_status_new
            - release_date_new (optional)
            - date_status_update_new (optional)
            - last_genebuild_update_new (optional)
        password: MySQL connection info
    """
    connection = pymysql.connect(
        host=db.host,
        user=db.user,
        password=db.password,
        port=db.port,
        database=db.database,
        autocommit=False,
    )

    # Track counts per column for summary
    update_counts = {
        "gb_status": 0,
        "release_date": 0,
        "date_status_update": 0,
        "last_genebuild_update": 0,
        "genebuild_version": 0,
        "release_type": 0,
    }

    try:
        with connection.cursor() as cursor:
            for _, row in updated_df.iterrows():
                genebuild_status_id = row["genebuild_status_id"]
                set_clauses = []
                values = []

                # gb_status is always updated
                set_clauses.append("gb_status = %s")
                values.append(row["gb_status_new"])
                update_counts["gb_status"] += 1

                # Optional fields
                optional_fields = [
                    ("release_date_new", "release_date"),
                    ("date_status_update_new", "date_status_update"),
                    ("last_genebuild_update_new", "last_genebuild_update"),
                    ("release_type_new", "release_type"),
                    ("genebuild_version_new", "genebuild_version"),
                ]

                updated_cols = ["gb_status"]
                for df_col, db_col in optional_fields:
                    val = row.get(df_col)
                    if pd.notnull(val):
                        set_clauses.append(f"{db_col} = %s")
                        values.append(val)
                        updated_cols.append(db_col)
                        update_counts[db_col] += 1

                if not set_clauses:
                    logger.info(f"No fields to update for genebuild_status_id {genebuild_status_id}")
                    continue

                sql = f"""
                    UPDATE genebuild_status
                    SET {', '.join(set_clauses)}
                    WHERE genebuild_status_id = %s
                """
                values.append(genebuild_status_id)
                cursor.execute(sql, values)

                logger.debug(
                    f"Updated genebuild_status_id {genebuild_status_id} with fields: {', '.join(updated_cols)}"
                )

        connection.commit()

        # Summary log
        logger.info(f"Finished updating {len(updated_df)} genebuild_status rows.")
        logger.info("Update summary per column:")
        for col, count in update_counts.items():
            logger.info(f"  {col}: {count} rows updated")

    except pymysql.Error as e:
        connection.rollback()
        logger.error("MySQL error: %s", e)
        raise

    finally:
        connection.close()


def main(
    registry_read_db: MySQLConfig,
    registry_write_db: MySQLConfig,
    production_db: MySQLConfig,
    test: bool,
    apply_method: bool,
    log_file: str | None = None,
) -> dict[str, pd.DataFrame]:

    if log_file:
        configure_log_file(log_file)

    logger.info("Only using the new registry.")
    logger.info("Fetching genebuild status from new registry.")
    gb_status = get_genebuild_status(registry_read_db)

    # Make sure we have a 'gca_accession' column
    if "gca_accession" not in gb_status.columns:
        logger.error("No 'gca_accession' column found in registry data.")
        return {}

    # Convert GCAs to tuple for SQL IN clause
    gca_tuple = tuple(gb_status["gca_accession"].unique())
    if len(gca_tuple) == 1:
        gca_tuple = (gca_tuple[0],)

    logger.info("Getting GCA status from production DB.")
    logger.info(f"Looking for {len(gca_tuple)} accessions in production DB")
    production_status = check_status_production_db(gca_tuple, production_db)

    # Ensure consistent column names
    if "gca_accession" not in production_status.columns:
        logger.error("Expected columns missing from production DB query.")
        return {}

    # Add missing method for live and handed over records
    logger.info("Looking for missing methods")
    missing_method = add_missing_methods(
        gb_status, production_status, apply_method and not test, registry_write_db
    )

    if production_status.empty:
        logger.warning("No production status found. Skipping merge and updates.")
        merged_df = gb_status.copy()
    else:
        logger.info("Merging dataframes.")
        production_status["gb_v_production"] = production_status["genebuild_version"]
        merge_keys = [
            "gca_accession",
            "annotation_method",
            "genebuild_version",
        ]
        dups = gb_status.groupby(merge_keys).size()
        if (dups > 1).any():
            logger.error("Duplicate registry records detected: %s", dups[dups > 1])
            raise ValueError("Registry contains non-unique keys for GCA/method/version.")

        prod_dups = production_status.groupby(merge_keys).size()
        if (prod_dups > 1).any():
            logger.error("Duplicate production records detected: %s", prod_dups[prod_dups > 1])
            raise ValueError("Production DB contains ambiguous records.")

        logger.info("Merging registry and production dataframes.")

        merged_df = pd.merge(
            gb_status,
            production_status,
            on=merge_keys,
            how="left",
            suffixes=("_registry", "_production"),
        )

    updates = get_status_updates(merged_df)

    if not test:
        logger.info("Changes found.")
        logger.info("Annotations that are updating:\n%s", updates.to_string(index=False))
        update_genebuild_status(updates, registry_write_db)
    else:
        logger.info("Test mode: no updates applied.")
        logger.info("Annotations that would be updated:\n%s", updates.to_string(index=False))

    return {
        "status_updates": updates,
        "method_updates": missing_method,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Update genebuild_status table from production DB.")
    add_mysql_arguments(parser, "registry_read", "Registry read-only", password_required=False)
    add_mysql_arguments(parser, "registry_write", "Registry write")
    add_mysql_arguments(parser, "production", "Production read-only", password_required=False)
    parser.add_argument("-t", "--test", action="store_true", help="Run in test mode (no DB updates)")
    parser.add_argument(
        "-am",
        "--apply_method",
        action="store_true",
        help="Apply method updates (default is stop)",
    )
    parser.add_argument("--log-file", help="Path where the run log should be written")

    args = parser.parse_args()

    main(
        mysql_config_from_args(args, "registry_read"),
        mysql_config_from_args(args, "registry_write"),
        mysql_config_from_args(args, "production"),
        args.test,
        args.apply_method,
        args.log_file,
    )
