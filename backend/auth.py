"""Local JWT authentication for the GenX research prototype.

Production deployments should provide GENX_JWT_SECRET and add email ownership
verification, rate limiting, password recovery, and HTTPS at the deployment edge.
"""

from __future__ import annotations

import base64
import hashlib
import hmac
import json
import logging
import os
import re
import secrets
import sqlite3
import time
from pathlib import Path
from typing import Any

from fastapi import HTTPException

LOGGER = logging.getLogger(__name__)
TOKEN_TTL_SECONDS = 8 * 60 * 60
PASSWORD_ITERATIONS = 310_000
ISSUER = "genx-local"
PERSONAL_EMAIL_DOMAINS = {
    "gmail.com", "googlemail.com", "yahoo.com", "yahoo.co.in", "outlook.com",
    "hotmail.com", "live.com", "icloud.com", "me.com", "proton.me", "protonmail.com",
    "aol.com", "rediffmail.com",
}
EMAIL_RE = re.compile(r"^[^\s@]+@[^\s@]+\.[^\s@]+$")


def _user_data_dir() -> Path:
    configured = os.environ.get("GENX_AUTH_DATA_DIR")
    path = Path(configured) if configured else Path(__file__).parent / "data" / "private"
    path.mkdir(parents=True, exist_ok=True)
    return path


def _jwt_secret() -> bytes:
    configured = os.environ.get("GENX_JWT_SECRET")
    if configured:
        secret = configured.encode("utf-8")
        if len(secret) < 32:
            raise RuntimeError("GENX_JWT_SECRET must be at least 32 bytes")
        return secret

    # Local-only convenience: persist a random key outside the repository.
    secret_path = _user_data_dir() / "jwt.secret"
    if secret_path.exists():
        return secret_path.read_bytes()
    secret = secrets.token_bytes(48)
    secret_path.write_bytes(secret)
    LOGGER.warning("Using a local development JWT secret from %s; configure GENX_JWT_SECRET in deployments", secret_path)
    return secret


def database_path() -> Path:
    return _user_data_dir() / "accounts.sqlite3"


def _connect() -> sqlite3.Connection:
    conn = sqlite3.connect(database_path(), timeout=10)
    conn.row_factory = sqlite3.Row
    return conn


def initialize_auth_store() -> None:
    with _connect() as conn:
        conn.execute("""
            CREATE TABLE IF NOT EXISTS users (
                id INTEGER PRIMARY KEY AUTOINCREMENT,
                institution TEXT NOT NULL,
                institution_key TEXT NOT NULL,
                email TEXT NOT NULL,
                email_key TEXT NOT NULL,
                password_salt BLOB NOT NULL,
                password_hash BLOB NOT NULL,
                created_at INTEGER NOT NULL,
                UNIQUE(institution_key, email_key)
            )
        """)


def normalize_identity(institution: str, email: str) -> tuple[str, str, str, str]:
    institution_clean = " ".join(institution.split())
    email_clean = email.strip()
    if not institution_clean or len(institution_clean) > 160:
        raise HTTPException(status_code=422, detail="Enter your college, institution, or university (maximum 160 characters).")
    if not EMAIL_RE.fullmatch(email_clean) or len(email_clean) > 254:
        raise HTTPException(status_code=422, detail="Enter a valid institutional email address.")
    email_key = email_clean.casefold()
    domain = email_key.rsplit("@", 1)[1]
    if domain in PERSONAL_EMAIL_DOMAINS:
        raise HTTPException(status_code=422, detail="Use an institution-issued email address rather than a personal email provider.")
    return institution_clean, institution_clean.casefold(), email_clean, email_key


def _password_hash(password: str, salt: bytes) -> bytes:
    return hashlib.pbkdf2_hmac("sha256", password.encode("utf-8"), salt, PASSWORD_ITERATIONS, dklen=32)


def create_user(institution: str, email: str, password: str) -> dict[str, Any]:
    initialize_auth_store()
    institution_clean, institution_key, email_clean, email_key = normalize_identity(institution, email)
    if len(password) < 12 or len(password) > 256:
        raise HTTPException(status_code=422, detail="Password must be between 12 and 256 characters.")
    salt = secrets.token_bytes(16)
    digest = _password_hash(password, salt)
    try:
        with _connect() as conn:
            cursor = conn.execute(
                "INSERT INTO users (institution,institution_key,email,email_key,password_salt,password_hash,created_at) VALUES (?,?,?,?,?,?,?)",
                (institution_clean, institution_key, email_clean, email_key, salt, digest, int(time.time())),
            )
            user_id = cursor.lastrowid
    except sqlite3.IntegrityError as exc:
        raise HTTPException(status_code=409, detail="An account for this institution and email already exists.") from exc
    return {"id": user_id, "institution": institution_clean, "email": email_clean}


def authenticate_user(email: str, password: str) -> dict[str, Any]:
    initialize_auth_store()
    email_clean = email.strip()
    if not EMAIL_RE.fullmatch(email_clean) or len(email_clean) > 254:
        raise HTTPException(status_code=422, detail="Enter a valid institutional email address.")
    email_key = email_clean.casefold()
    if email_key.rsplit("@", 1)[1] in PERSONAL_EMAIL_DOMAINS:
        raise HTTPException(status_code=422, detail="Use an institution-issued email address rather than a personal email provider.")
    with _connect() as conn:
        rows = conn.execute(
            "SELECT id,institution,email,password_salt,password_hash FROM users WHERE email_key=?",
            (email_key,),
        ).fetchall()
    matches = [
        row for row in rows
        if hmac.compare_digest(_password_hash(password, row["password_salt"]), row["password_hash"])
    ]
    if len(matches) != 1:
        raise HTTPException(status_code=401, detail="Email or password is incorrect.")
    row = matches[0]
    return {"id": row["id"], "institution": row["institution"], "email": row["email"]}


def _b64url(value: bytes) -> str:
    return base64.urlsafe_b64encode(value).rstrip(b"=").decode("ascii")


def _unb64url(value: str) -> bytes:
    return base64.urlsafe_b64decode(value + "=" * (-len(value) % 4))


def issue_access_token(user: dict[str, Any]) -> str:
    now = int(time.time())
    header = {"alg": "HS256", "typ": "JWT"}
    payload = {
        "sub": str(user["id"]), "email": user["email"], "institution": user["institution"],
        "iss": ISSUER, "iat": now, "exp": now + TOKEN_TTL_SECONDS,
    }
    signing_input = f"{_b64url(json.dumps(header, separators=(',', ':')).encode())}.{_b64url(json.dumps(payload, separators=(',', ':')).encode())}"
    signature = hmac.new(_jwt_secret(), signing_input.encode("ascii"), hashlib.sha256).digest()
    return f"{signing_input}.{_b64url(signature)}"


def decode_access_token(token: str) -> dict[str, Any]:
    try:
        header_part, payload_part, signature_part = token.split(".")
        signing_input = f"{header_part}.{payload_part}"
        expected = hmac.new(_jwt_secret(), signing_input.encode("ascii"), hashlib.sha256).digest()
        if not hmac.compare_digest(expected, _unb64url(signature_part)):
            raise ValueError("invalid signature")
        header = json.loads(_unb64url(header_part))
        payload = json.loads(_unb64url(payload_part))
        if header != {"alg": "HS256", "typ": "JWT"} or payload.get("iss") != ISSUER:
            raise ValueError("invalid token metadata")
        if int(payload["exp"]) <= int(time.time()) or not payload.get("sub"):
            raise ValueError("expired token")
        return payload
    except (ValueError, KeyError, TypeError, json.JSONDecodeError, UnicodeDecodeError) as exc:
        raise HTTPException(status_code=401, detail="Your session is invalid or expired. Please sign in again.") from exc

