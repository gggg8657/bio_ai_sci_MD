"""
FastAPI Application Factory
=============================
Entry point for the pipeline monitoring API.

Usage:
    uvicorn backend.main:app --host 0.0.0.0 --port 8787 --reload

Or programmatically:
    from backend.main import create_app
    app = create_app()
"""
from __future__ import annotations

from fastapi import FastAPI, Request
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse

from backend.routers import status, analysis, validation, experiment, admet, static, settings
from backend.state import PORT


def create_app() -> FastAPI:
    """Create and configure the FastAPI application.

    Router prefix structure is designed for future multi-pipeline support:
        /api/          — current pyrosetta pipeline (default)
        /api/v1/silo-a/  — future 3-ARM virtual screening pipeline
        /api/v1/silo-b/  — future SST-14 mutation simulation pipeline

    To add a new pipeline, create a new router module and include it
    with the appropriate prefix, e.g.:
        app.include_router(silo_a_router, prefix="/api/v1/silo-a")
    """
    app = FastAPI(
        title="AI4Sci Pipeline Monitor",
        description="Pipeline monitoring API for SSTR2 radiopharmaceutical candidate screening",
        version="2.0.0",
    )

    # CORS — replaces manual header injection in legacy server
    app.add_middleware(
        CORSMiddleware,
        allow_origins=["http://localhost:5173", "http://localhost:8787"],
        allow_methods=["GET", "POST", "OPTIONS"],
        allow_headers=["Content-Type"],
    )

    # Standard error response: {"error": str, "detail": str, "status_code": int}
    @app.exception_handler(Exception)
    async def global_exception_handler(request: Request, exc: Exception):
        return JSONResponse(
            status_code=500,
            content={
                "error": "InternalServerError",
                "detail": "Internal server error",
                "status_code": 500,
            },
        )

    from fastapi.exceptions import HTTPException as FastAPIHTTPException

    @app.exception_handler(FastAPIHTTPException)
    async def http_exception_handler(request: Request, exc: FastAPIHTTPException):
        return JSONResponse(
            status_code=exc.status_code,
            content={
                "error": "HTTPException",
                "detail": exc.detail,
                "status_code": exc.status_code,
            },
        )

    from fastapi.exceptions import RequestValidationError

    @app.exception_handler(RequestValidationError)
    async def validation_exception_handler(request: Request, exc: RequestValidationError):
        return JSONResponse(
            status_code=422,
            content={
                "error": "ValidationError",
                "detail": str(exc),
                "status_code": 422,
            },
        )

    # All current routers under /api prefix
    # Extension point: future pipeline routers can be added here with
    # versioned prefixes (e.g. /api/v1/pyrosetta, /api/v1/silo-a)
    app.include_router(status.router,      prefix="/api", tags=["status"])
    app.include_router(analysis.router,    prefix="/api", tags=["analysis"])
    app.include_router(validation.router,  prefix="/api", tags=["validation"])
    app.include_router(experiment.router,  prefix="/api", tags=["experiment"])
    app.include_router(admet.router,       prefix="/api", tags=["admet"])
    app.include_router(static.router,      prefix="/api", tags=["static"])
    app.include_router(settings.router,    prefix="/api", tags=["settings"])

    return app


# Module-level app for `uvicorn backend.main:app`
app = create_app()


if __name__ == "__main__":
    import uvicorn
    uvicorn.run("backend.main:app", host="0.0.0.0", port=PORT, reload=True)
