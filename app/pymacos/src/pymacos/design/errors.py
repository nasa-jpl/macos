"""The error and warning classes of the design layer: each carries the identifier MATLAB gives it."""


class DesignError(ValueError):
    """A refusal that MATLAB raises with error('<identifier>', ...).  `.identifier` holds the identifier (for example
    'macos:design:seidel_seed:zeroR'); str() is the message."""

    def __init__(self, identifier, message):
        super().__init__(message)
        self.identifier = identifier


class DesignWarning(UserWarning):
    """A warning that MATLAB raises with warning('<identifier>', ...).  `.identifier` holds the identifier (for
    example 'macos:design:Telescope:imageMoved'); str() is the message.  Raise it with
    `warnings.warn(DesignWarning(identifier, message))`."""

    def __init__(self, identifier, message):
        super().__init__(message)
        self.identifier = identifier
