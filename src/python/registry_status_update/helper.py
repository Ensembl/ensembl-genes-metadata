from dataclasses import dataclass
from typing import Optional

import pymysql
from logger_settings import get_logger

logger = get_logger(__name__)


@dataclass(frozen=True)
class MySQLConfig:
    host: str
    user: str
    password: Optional[str]
    port: int
    database: str


def add_mysql_arguments(parser, prefix: str, description: str, password_required: bool = True) -> None:
    """Add required command-line options for one MySQL connection."""
    option = f"{prefix}-"
    parser.add_argument(f"--{option}host", required=True, help=f"{description} MySQL host")
    parser.add_argument(f"--{option}user", required=True, help=f"{description} MySQL user")
    parser.add_argument(
        f"--{option}password",
        required=password_required,
        default=None,
        help=f"{description} MySQL password",
    )
    parser.add_argument(
        f"--{option}port", required=True, type=int, help=f"{description} MySQL port"
    )
    parser.add_argument(f"--{option}database", required=True, help=f"{description} MySQL database")


def mysql_config_from_args(args, prefix: str) -> MySQLConfig:
    option = f"{prefix}_"
    return MySQLConfig(
        host=getattr(args, f"{option}host"),
        user=getattr(args, f"{option}user"),
        password=getattr(args, f"{option}password"),
        port=getattr(args, f"{option}port"),
        database=getattr(args, f"{option}database"),
    )


def mysql_fetch_data(
    query: str, host: str, user: str, password: Optional[str], port: int, database: str
) -> list[dict]:
    """
    Execute a MySQL query and return the results as a list of dictionaries.

    Args:
        query (str): SQL query to execute.
        host (str): MySQL host.
        user (str): MySQL username.
        password (str): MySQL password.
        port (int): MySQL port.
        database (str): Database name.

    Returns:
        list[dict]: List of rows as dictionaries.
    """
    try:
        conn = pymysql.connect(
            host=host,
            user=user,
            password=password,
            port=port,
            database=database,
            cursorclass=pymysql.cursors.DictCursor,
        )

        with conn, conn.cursor() as cursor:
            cursor.execute(query)
            results = cursor.fetchall()
            logger.info(f"Query returned {len(results)} rows.")
            return results

    except pymysql.MySQLError as e:
        logger.error(f"MySQL error: {e}")
        raise
