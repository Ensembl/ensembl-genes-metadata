import pandas as pd
import pymysql
from helper import MySQLConfig
from logger_settings import get_logger

logger = get_logger(__name__)


def add_missing_methods(
    gb_status: pd.DataFrame,
    production_status: pd.DataFrame,
    apply_method: bool,
    db: MySQLConfig,
) -> pd.DataFrame:
    """
    Fill missing annotation_method in live or handed_over rows using production data,
    and optionally update the database. Returns only the rows that were filled.
    """

    # Merge registry and production data
    df = pd.merge(
        gb_status, production_status, on="gca_accession", how="left", suffixes=("_registry", "_production")
    )

    # Fill missing annotation_method for live/handed_over rows
    condition_missing = (
        df["gb_status"].isin(["live", "handed_over", "completed"])
        & df["annotation_method_registry"].isna()
        & df["annotation_method_production"].notna()
    )
    df.loc[condition_missing, "annotation_method_new"] = df.loc[
        condition_missing, "annotation_method_production"
    ]

    updated_df = df[condition_missing].copy()
    logger.info(f"Filled missing annotation_method for {len(updated_df)} rows")

    if apply_method and not updated_df.empty:
        connection = None
        try:
            connection = pymysql.connect(
                host=db.host,
                user=db.user,
                password=db.password,
                port=db.port,
                database=db.database,
                autocommit=False,
            )

            with connection.cursor() as cursor:
                for _, row in updated_df.iterrows():
                    sql = """
                        UPDATE genebuild_status
                        SET annotation_method = %s
                        WHERE genebuild_status_id = %s
                    """
                    cursor.execute(sql, (row["annotation_method_new"], row["genebuild_status_id"]))

            connection.commit()
            logger.info(f"Updated {len(updated_df)} genebuild_status rows in the database")

        except pymysql.Error as e:
            connection.rollback()
            logger.error(f"MySQL error: {e}")
            raise

        finally:
            if connection is not None:
                connection.close()
    else:
        logger.info("No method updates applied.")
        if not updated_df.empty:
            logger.info("Rows that would be updated (method)\n%s", updated_df.to_string(index=False))

    return updated_df
