import importlib
import os
from logging.config import fileConfig
from logging import getLogger, basicConfig

from ._logging import USE_LOGURU

__credits__ = "https://github.com/amnona/dbbact-calour/graphs/contributors"
__version__ = '2026.12.31'


def get_resource_filename(package, resource):
	'''Return the filesystem path for a package resource.'''
	module = importlib.import_module(package)
	if module.__file__ is None:
		raise ImportError('Package %s has no filesystem location' % package)
	return os.path.join(os.path.dirname(module.__file__), resource)

# from .dbbact import DBBact

# load the logger config (only needed when using the standard logging module. loguru has its own handlers)
if not USE_LOGURU:
	try:
		# get the logger config file location
		log_file = get_resource_filename(__package__, 'log.cfg')
		# set the logger output according to log.cfg
		# setting False allows other logger to print log.
		fileConfig(log_file, disable_existing_loggers=False)
	except:
		print('failed to load logging config file')
		basicConfig(format='%(levelname)s:%(message)s')

print('creating logger')
logger = getLogger(__package__)
# use the calour logger as the parent, so the calour log level (i.e. ca.set_log_level()) is always used also for dbbact_calour.
# This is the standard logging logger also when using loguru, since the log level is always taken from it (see _logging.py)
# NOTE: do not set the level of the dbbact_calour loggers here, since it will override the calour level
logger.parent = getLogger('calour')
