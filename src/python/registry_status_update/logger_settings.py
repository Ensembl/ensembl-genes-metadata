import logging
from datetime import datetime
from pathlib import Path


def get_logger(name: str = __name__) -> logging.Logger:
    """Configure and return a logger with console output.

    File output is added explicitly by :func:`configure_log_file`.
    """
    logger = logging.getLogger(name)
    logger.setLevel(logging.INFO)

    if not logger.handlers:
        sh = logging.StreamHandler()
        sh.setLevel(logging.INFO)
        sh.setFormatter(logging.Formatter("%(asctime)s [%(levelname)s] %(message)s"))
        logger.addHandler(sh)

    logger.info("Logging started.")
    return logger


def configure_log_file(log_file: str) -> None:
    """Add the requested log file to all registry-status module loggers.

    ``{date}`` and ``{time}`` in the path are expanded per run, allowing old
    run logs to be retained as separate files.
    """
    now = datetime.now()
    log_file = log_file.format(date=now.strftime("%Y-%m-%d"), time=now.strftime("%H%M%S"))
    path = Path(log_file).expanduser().resolve()
    path.parent.mkdir(parents=True, exist_ok=True)
    formatter = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s")

    loggers = [logging.getLogger()]
    loggers.extend(
        logger
        for logger in logging.Logger.manager.loggerDict.values()
        if isinstance(logger, logging.Logger)
    )
    for logger in loggers:
        if logger.name not in {"helper", "logger_settings", "missing_method", "production_check", "update_annotation_status"}:
            continue
        if any(getattr(handler, "_gb_status_log_file", None) == str(path) for handler in logger.handlers):
            continue
        handler = logging.FileHandler(path)
        handler.setLevel(logging.INFO)
        handler.setFormatter(formatter)
        handler._gb_status_log_file = str(path)
        logger.addHandler(handler)
