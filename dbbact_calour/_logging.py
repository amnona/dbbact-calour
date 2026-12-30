'''Logging for dbbact-calour: uses loguru if it is installed, otherwise the standard logging module

Usage (same as the logging module):

	from ._logging import getLogger
	logger = getLogger(__name__)
'''
import logging

try:
	from loguru import logger as _loguru_logger
except ImportError:
	_loguru_logger = None

USE_LOGURU = _loguru_logger is not None


class _LoguruLogger:
	'''Send log messages to loguru, using the level of the standard logging logger with the same name.

	loguru does not have per-logger levels, so we take the level from the standard logger.
	This way ca.set_log_level() and DBBact.set_log_level() work the same with and without loguru, and we do not need to modify the loguru handlers (which belong to the user).
	'''
	def __init__(self, name):
		self._std_logger = logging.getLogger(name)

	def _log(self, level, msg, args, exception=None):
		if not self._std_logger.isEnabledFor(level):
			return
		# same formatting as the logging module (%). The message is passed to loguru without arguments, so { } in it are not modified
		msg = str(msg)
		if args:
			msg = msg % args
		# depth=2 so loguru shows the function calling debug()/info()/... and not this class
		_loguru_logger.opt(depth=2, exception=exception).log(logging.getLevelName(level), msg)

	def debug(self, msg, *args):
		self._log(logging.DEBUG, msg, args)

	def info(self, msg, *args):
		self._log(logging.INFO, msg, args)

	def warning(self, msg, *args):
		self._log(logging.WARNING, msg, args)

	def error(self, msg, *args):
		self._log(logging.ERROR, msg, args)

	def critical(self, msg, *args):
		self._log(logging.CRITICAL, msg, args)

	def exception(self, msg, *args):
		self._log(logging.ERROR, msg, args, exception=True)


def getLogger(name):
	'''Get the logger for a dbbact-calour module

	Parameters
	----------
	name: str
		the logger name (usually __name__)

	Returns
	-------
	logging.Logger, or an object with the same debug()/info()/warning()/error()/critical()/exception() methods if loguru is installed
	'''
	if USE_LOGURU:
		return _LoguruLogger(name)
	return logging.getLogger(name)
