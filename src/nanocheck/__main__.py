"""Allow ``python -m nanocheck`` to invoke the CLI."""

from .cli import main


raise SystemExit(main())
