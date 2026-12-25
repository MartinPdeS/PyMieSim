"""Release version maintained by martinpdes-maintenance."""

__version__ = version = "6.8.0"
# Keep the numeric release tuple stable. The full string retains any rc suffix.
__version_tuple__ = version_tuple = tuple(int(part) for part in version.partition("rc")[0].split("."))
__commit_id__ = commit_id = None
