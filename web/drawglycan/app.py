"""Flask application serving the pyDrawGlycan website."""

from __future__ import annotations

import os
from pathlib import Path

from flask import Flask, jsonify, make_response, render_template, request, send_file
from werkzeug.exceptions import BadRequest, RequestEntityTooLarge
from werkzeug.middleware.proxy_fix import ProxyFix

try:
    from .rendering import DrawingRequest, DrawingRequestError, render_drawing
except ImportError:
    from rendering import DrawingRequest, DrawingRequestError, render_drawing

WEB_ROOT = Path(__file__).resolve().parent
URL_PREFIX = "/drawglycan"
MAX_REQUEST_BYTES = 32 * 1024


def create_app() -> Flask:
    """Create and configure the pyDrawGlycan Flask application.

    Returns:
        Configured Flask application.
    """
    app = Flask(
        __name__,
        template_folder=str(WEB_ROOT / "templates"),
        static_folder=str(WEB_ROOT / "static"),
        static_url_path=f"{URL_PREFIX}/static",
    )
    app.config["MAX_CONTENT_LENGTH"] = MAX_REQUEST_BYTES

    if os.environ.get("PYDRAWGLYCAN_TRUST_PROXY", "").strip() == "1":
        app.wsgi_app = ProxyFix(app.wsgi_app, x_for=1, x_proto=1, x_host=1)

    @app.after_request
    def add_security_headers(response):
        response.headers.setdefault("X-Content-Type-Options", "nosniff")
        response.headers.setdefault(
            "Referrer-Policy", "strict-origin-when-cross-origin"
        )
        response.headers.setdefault(
            "Content-Security-Policy",
            "default-src 'self'; img-src 'self' blob: data:; "
            "script-src 'self'; style-src 'self'; connect-src 'self'; "
            "object-src 'none'; base-uri 'self'; frame-ancestors 'self'",
        )
        return response

    def render_response(values):
        """Validate and render options shared by query links and the JSON API."""
        try:
            drawing_request = DrawingRequest.from_mapping(values)
            rendered = render_drawing(drawing_request)
        except DrawingRequestError as exc:
            return _error_response(str(exc), 400)
        except Exception:
            app.logger.exception("Unexpected pyDrawGlycan rendering failure")
            return _error_response("The drawing could not be generated.", 500)

        response = make_response(rendered.content)
        response.headers["Content-Type"] = rendered.media_type
        response.headers["Content-Disposition"] = (
            f'attachment; filename="{rendered.filename}"'
            if request.args.get("download") == "1"
            else f'inline; filename="{rendered.filename}"'
        )
        response.headers["X-PyDrawGlycan-Analyte"] = rendered.analyte
        response.headers["Cache-Control"] = "no-store"
        if rendered.media_type == "image/svg+xml":
            # Matplotlib uses inline styles for fills, outlines, and labels.
            response.headers["Content-Security-Policy"] = (
                "default-src 'none'; style-src 'unsafe-inline'; "
                "base-uri 'none'; frame-ancestors 'self'"
            )
        return response

    @app.get(f"{URL_PREFIX}/")
    def index():
        if "iupac" not in request.args:
            return render_template("index.html")
        duplicates = sorted(
            key for key in request.args if len(request.args.getlist(key)) > 1
        )
        if duplicates:
            return _error_response("Duplicate query option(s): " + ", ".join(duplicates), 400)
        values = request.args.to_dict()
        reserved = sorted({"structure", "format"} & values.keys())
        if reserved:
            return _error_response(
                "Unsupported query option(s): " + ", ".join(reserved)
                + ". Use iupac for the structure; query links always return SVG.",
                400,
            )
        values["structure"] = values.pop("iupac")
        values["format"] = "svg"
        values.pop("download", None)
        return render_response(values)

    @app.get(f"{URL_PREFIX}/examples/")
    def examples():
        gallery = WEB_ROOT / "drawglycan_examples.html"
        if not gallery.is_file():
            return (
                "The example gallery has not been generated. "
                "Run python build_examples.py in the web/pydrawglycan folder.",
                404,
                {"Content-Type": "text/plain; charset=utf-8"},
            )
        response = send_file(gallery, mimetype="text/html")
        # The generated gallery is deliberately self-contained, so permit its
        # trusted inline CSS and copy-button script while keeping other sources off.
        response.headers["Content-Security-Policy"] = (
            "default-src 'none'; img-src data:; style-src 'unsafe-inline'; "
            "script-src 'unsafe-inline'; base-uri 'none'; frame-ancestors 'self'"
        )
        return response

    @app.post(f"{URL_PREFIX}/api/render")
    def render_api():
        if not request.is_json:
            return _error_response("Send the drawing options as JSON.", 415)
        try:
            values = request.get_json()
        except RequestEntityTooLarge:
            raise
        except BadRequest:
            return _error_response("The JSON request body is invalid.", 400)
        return render_response(values)

    @app.get(f"{URL_PREFIX}/healthz")
    def healthz():
        return jsonify(status="ok")

    @app.errorhandler(RequestEntityTooLarge)
    def request_too_large(_error):
        return _error_response("The request body must not exceed 32 KB.", 413)

    return app


def _error_response(message: str, status: int):
    """Return a consistent JSON error response."""
    response = jsonify(error=message)
    response.status_code = status
    response.headers["Cache-Control"] = "no-store"
    return response


if __name__ == "__main__":
    create_app().run(
        host=os.environ.get("PYDRAWGLYCAN_HOST", "127.0.0.1"),
        port=int(os.environ.get("PYDRAWGLYCAN_PORT", "8010")),
        debug=False,
    )
