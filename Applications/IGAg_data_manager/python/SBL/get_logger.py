# logging stuff
import logging

log_file_name = 'IGAg_data_manager_log.txt'
def get_logger(name):
    logger = logging.getLogger(name)
    logger.setLevel(logging.INFO)
    # create a file handler
    log_handler = logging.FileHandler(log_file_name)
    log_handler.setLevel(logging.INFO)
    logger.addHandler(log_handler)
    # No output on stdout
    logger.propagate = False
    return logger
