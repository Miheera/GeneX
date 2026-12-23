"""Self-contained dual-driver authentication storage for local and production use."""
from __future__ import annotations

import hashlib
import hmac
import logging
import os
import re
import secrets
import smtplib
import sqlite3
import ssl
import time
import uuid
from email.message import EmailMessage
from pathlib import Path
from typing import Any

from fastapi import HTTPException, Request

try:
    import psycopg2
    from psycopg2.extras import RealDictCursor
    IntegrityError = psycopg2.IntegrityError
except ImportError:  # SQLite development must not require PostgreSQL dependencies.
    psycopg2 = None
    RealDictCursor = None
    IntegrityError = sqlite3.IntegrityError

try:
    from dotenv import load_dotenv
    load_dotenv(Path(__file__).parents[1] / ".env", override=False)
except ImportError:
    pass

LOGGER = logging.getLogger(__name__)
EMAIL_RE = re.compile(r"^[^\s@]+@[^\s@]+\.[^\s@]+$")
EMAIL_GENERIC = "If an account exists for that email, a reset link is on its way."
SIGNUP_GENERIC = "If you can register with this email, we sent a verification link."
_DUMMY_HASH = None

DATABASE_URL = os.getenv("DATABASE_URL", "").strip()
IS_POSTGRES = DATABASE_URL.startswith(("postgres://", "postgresql://"))
DB_PATH = Path(os.getenv("GENX_AUTH_DATA_DIR", Path(__file__).parent / "data")) / "accounts.sqlite3"

SQLITE_SCHEMA = (
    """CREATE TABLE IF NOT EXISTS users (
        id TEXT PRIMARY KEY, email TEXT NOT NULL UNIQUE, name TEXT NOT NULL,
        institution TEXT, research_area TEXT, pending_email TEXT, password_hash TEXT NOT NULL,
        email_verified_at BIGINT, created_at BIGINT NOT NULL, updated_at BIGINT NOT NULL
    )""",
    """CREATE TABLE IF NOT EXISTS sessions (
        id TEXT PRIMARY KEY, user_id TEXT NOT NULL REFERENCES users(id) ON DELETE CASCADE,
        expires_at BIGINT NOT NULL, created_at BIGINT NOT NULL, last_used_at BIGINT NOT NULL,
        user_agent TEXT, ip TEXT
    )""",
    """CREATE TABLE IF NOT EXISTS email_tokens (
        id TEXT PRIMARY KEY, user_id TEXT NOT NULL REFERENCES users(id) ON DELETE CASCADE,
        type TEXT NOT NULL CHECK(type IN ('verify','reset','email_change')),
        token_hash TEXT NOT NULL UNIQUE, expires_at BIGINT NOT NULL, used_at BIGINT,
        created_at BIGINT NOT NULL
    )""",
    """CREATE TABLE IF NOT EXISTS auth_attempts (
        id INTEGER PRIMARY KEY AUTOINCREMENT, action TEXT NOT NULL,
        key_hash TEXT NOT NULL, created_at BIGINT NOT NULL
    )""",
    """CREATE TABLE IF NOT EXISTS user_preferences (
        user_id TEXT PRIMARY KEY REFERENCES users(id) ON DELETE CASCADE,
        theme TEXT NOT NULL DEFAULT 'system', default_perturbation TEXT NOT NULL DEFAULT 'inhibition',
        default_signal_scale INTEGER NOT NULL DEFAULT 50, default_network_view TEXT NOT NULL DEFAULT 'seeds',
        updated_at INTEGER NOT NULL
    )""",
    """CREATE TABLE IF NOT EXISTS schema_migrations (
        version INTEGER PRIMARY KEY, applied_at DATETIME DEFAULT CURRENT_TIMESTAMP
    )""",
    "CREATE INDEX IF NOT EXISTS sessions_user_id_idx ON sessions(user_id)",
    "CREATE INDEX IF NOT EXISTS email_tokens_user_type_idx ON email_tokens(user_id,type)",
    "CREATE INDEX IF NOT EXISTS auth_attempts_lookup_idx ON auth_attempts(action,key_hash,created_at)",
    "CREATE INDEX IF NOT EXISTS user_preferences_user_idx ON user_preferences(user_id)",
)

POSTGRES_SCHEMA = (
    """CREATE TABLE IF NOT EXISTS users (
        id TEXT PRIMARY KEY, email TEXT NOT NULL UNIQUE, name TEXT NOT NULL,
        institution TEXT, research_area TEXT, pending_email TEXT, password_hash TEXT NOT NULL,
        email_verified_at BIGINT, created_at BIGINT NOT NULL, updated_at BIGINT NOT NULL
    )""",
    """CREATE TABLE IF NOT EXISTS sessions (
        id TEXT PRIMARY KEY, user_id TEXT NOT NULL REFERENCES users(id) ON DELETE CASCADE,
        expires_at BIGINT NOT NULL, created_at BIGINT NOT NULL, last_used_at BIGINT NOT NULL,
        user_agent TEXT, ip TEXT
    )""",
    """CREATE TABLE IF NOT EXISTS email_tokens (
        id TEXT PRIMARY KEY, user_id TEXT NOT NULL REFERENCES users(id) ON DELETE CASCADE,
        type TEXT NOT NULL CHECK(type IN ('verify','reset','email_change')),
        token_hash TEXT NOT NULL UNIQUE, expires_at BIGINT NOT NULL, used_at BIGINT,
        created_at BIGINT NOT NULL
    )""",
    """CREATE TABLE IF NOT EXISTS auth_attempts (
        id SERIAL PRIMARY KEY, action TEXT NOT NULL, key_hash TEXT NOT NULL, created_at BIGINT NOT NULL
    )""",
    """CREATE TABLE IF NOT EXISTS user_preferences (
        user_id TEXT PRIMARY KEY REFERENCES users(id) ON DELETE CASCADE,
        theme TEXT NOT NULL DEFAULT 'system', default_perturbation TEXT NOT NULL DEFAULT 'inhibition',
        default_signal_scale INTEGER NOT NULL DEFAULT 50, default_network_view TEXT NOT NULL DEFAULT 'seeds',
        updated_at BIGINT NOT NULL
    )""",
    """CREATE TABLE IF NOT EXISTS schema_migrations (
        version INTEGER PRIMARY KEY, applied_at TIMESTAMPTZ DEFAULT CURRENT_TIMESTAMP
    )""",
    "CREATE INDEX IF NOT EXISTS sessions_user_id_idx ON sessions(user_id)",
    "CREATE INDEX IF NOT EXISTS email_tokens_user_type_idx ON email_tokens(user_id,type)",
    "CREATE INDEX IF NOT EXISTS auth_attempts_lookup_idx ON auth_attempts(action,key_hash,created_at)",
    "CREATE INDEX IF NOT EXISTS user_preferences_user_idx ON user_preferences(user_id)",
)


def execute_query(conn, query: str, params=()):
    """Run a statement using the active driver's placeholder and cursor conventions."""
    if IS_POSTGRES:
        query = query.replace("?", "%s")
        cursor = conn.cursor()
    else:
        cursor = conn.cursor()
    cursor.execute(query, params)
    return cursor


class _Connection:
    """Connection context that commits on success and rolls back on failure."""
    def __init__(self, raw):
        self.raw = raw

    def execute(self, query, params=()):
        return execute_query(self.raw, query, params)

    def executemany(self, query, params):
        if IS_POSTGRES:
            query = query.replace("?", "%s")
        cursor = self.raw.cursor()
        cursor.executemany(query, params)
        return cursor

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        try:
            self.raw.commit() if exc_type is None else self.raw.rollback()
        finally:
            self.raw.close()


def get_db_connection():
    """Connect to Render PostgreSQL when configured, otherwise local SQLite."""
    global DATABASE_URL, IS_POSTGRES
    DATABASE_URL = os.getenv("DATABASE_URL", "").strip()
    IS_POSTGRES = DATABASE_URL.startswith(("postgres://", "postgresql://"))
    if IS_POSTGRES:
        if psycopg2 is None:
            raise RuntimeError("DATABASE_URL selects PostgreSQL, but psycopg2 is not installed.")
        return _Connection(psycopg2.connect(DATABASE_URL, cursor_factory=RealDictCursor))
    db_path = Path(os.getenv("GENX_AUTH_DATA_DIR", str(DB_PATH.parent))) / DB_PATH.name
    db_path.parent.mkdir(parents=True, exist_ok=True)
    raw = sqlite3.connect(str(db_path))
    raw.row_factory = sqlite3.Row
    raw.execute("PRAGMA foreign_keys = ON")
    return _Connection(raw)


def _connect():
    """Backward-compatible alias for existing auth operations."""
    return get_db_connection()


def init_db() -> None:
    """Create the complete auth schema for the selected database driver."""
    global DATABASE_URL, IS_POSTGRES
    DATABASE_URL = os.getenv("DATABASE_URL", "").strip()
    IS_POSTGRES = DATABASE_URL.startswith(("postgres://", "postgresql://"))
    schema = POSTGRES_SCHEMA if IS_POSTGRES else SQLITE_SCHEMA
    with get_db_connection() as conn:
        for statement in schema:
            conn.execute(statement)
        conn.execute("INSERT INTO schema_migrations(version) VALUES(?) ON CONFLICT(version) DO NOTHING", (1,))

def _password_context():
    try:
        from argon2 import PasswordHasher
        from argon2.low_level import Type
        return PasswordHasher(type=Type.ID, time_cost=3, memory_cost=65536, parallelism=2, hash_len=32, salt_len=16)
    except ImportError as exc:
        raise RuntimeError("Install backend requirements to enable Argon2id password hashing.") from exc


def _common_passwords() -> set[str]:
    path = Path(__file__).parent / "data" / "common_passwords.txt"
    try:
        return {line.strip().casefold() for line in path.read_text(encoding="utf-8").splitlines() if line.strip() and not line.startswith("#")}
    except OSError:
        return {"password123456", "123456789012", "qwerty123456", "letmein123456", "welcome123456"}


def validate_password(password: str) -> None:
    if len(password) < 12 or len(password) > 256:
        raise HTTPException(status_code=422, detail="Use a password between 12 and 256 characters.")
    if password.casefold() in _common_passwords():
        raise HTTPException(status_code=422, detail="Choose a less common password.")


def _make_password_hash(password: str) -> str:
    try:
        return _password_context().hash(password)
    except RuntimeError:
        try:
            import bcrypt
        except ImportError as exc:
            raise RuntimeError("Install Argon2id or bcrypt support from backend requirements.") from exc
        return bcrypt.hashpw(password.encode("utf-8"), bcrypt.gensalt(rounds=12)).decode("ascii")


def _hash_password(password: str) -> str:
    validate_password(password)
    return _make_password_hash(password)


def _check_password(stored_hash: str, password: str) -> tuple[bool, bool]:
    """Return (matches, needs_rehash); transparently upgrade legacy PBKDF2 hashes."""
    if stored_hash.startswith("pbkdf2$"):
        try:
            _, rounds, salt_hex, digest_hex = stored_hash.split("$", 3)
            digest = hashlib.pbkdf2_hmac("sha256", password.encode(), bytes.fromhex(salt_hex), int(rounds), dklen=32)
            return hmac.compare_digest(digest.hex(), digest_hex), True
        except (ValueError, TypeError):
            return False, False
    if stored_hash.startswith(("$2a$", "$2b$", "$2y$")):
        try:
            import bcrypt
            matches = bcrypt.checkpw(password.encode("utf-8"), stored_hash.encode("ascii"))
        except (ImportError, ValueError, TypeError):
            return False, False
        try:
            _password_context()
            can_upgrade = True
        except RuntimeError:
            can_upgrade = False
        return matches, can_upgrade
    hasher = _password_context()
    try:
        return hasher.verify(stored_hash, password), hasher.check_needs_rehash(stored_hash)
    except Exception:
        return False, False


def initialize_auth_store() -> None:
    init_db()

def _normalize_email(email: str) -> str:
    value = email.strip().lower()
    if not EMAIL_RE.fullmatch(value) or len(value) > 254:
        raise HTTPException(status_code=422, detail="Enter a valid email address.")
    return value


def _user_dict(row) -> dict[str, Any]:
    return {"id": row["id"], "name": row["name"], "email": row["email"],
            "institution": row["institution"], "emailVerified": row["email_verified_at"] is not None}


def profile_for_user(user_id: str) -> dict[str, Any] | None:
    with _connect() as conn:
        row = conn.execute("SELECT * FROM users WHERE id=?", (user_id,)).fetchone()
        if not row: return None
        return {**_user_dict(row), "researchArea": row["research_area"], "createdAt": row["created_at"]}


def update_profile(user_id: str, name: str, institution: str | None, research_area: str | None) -> dict[str, Any]:
    name = " ".join(name.split())
    if not name or len(name) > 120: raise HTTPException(status_code=422, detail="Enter your name (maximum 120 characters).")
    institution = " ".join(institution.split()) if institution else None
    research_area = " ".join(research_area.split()) if research_area else None
    if institution and len(institution) > 160: raise HTTPException(status_code=422, detail="Institution must be 160 characters or fewer.")
    if research_area and len(research_area) > 240: raise HTTPException(status_code=422, detail="Research area must be 240 characters or fewer.")
    with _connect() as conn:
        conn.execute("UPDATE users SET name=?,institution=?,research_area=?,updated_at=? WHERE id=?", (name,institution,research_area,int(time.time()),user_id))
    return profile_for_user(user_id)


def change_password(user_id: str, current_password: str, new_password: str, current_cookie: str | None) -> None:
    with _connect() as conn:
        row = conn.execute("SELECT password_hash,email,name FROM users WHERE id=?", (user_id,)).fetchone()
        if not row or not _check_password(row["password_hash"], current_password)[0]:
            raise HTTPException(status_code=401, detail="Current password is incorrect.")
        password_hash = _hash_password(new_password)
        conn.execute("UPDATE users SET password_hash=?,updated_at=? WHERE id=?", (password_hash,int(time.time()),user_id))
        current_hash = None
        if current_cookie:
            try: current_hash = hashlib.sha256(bytes.fromhex(current_cookie)).hexdigest()
            except ValueError: pass
        if current_hash: conn.execute("DELETE FROM sessions WHERE user_id=? AND id<>?", (user_id,current_hash))
        else: conn.execute("DELETE FROM sessions WHERE user_id=?", (user_id,))
    _try_send_email(row["email"], "Your GenX password was changed", "Your GenX password was changed.\n")


def list_sessions(user_id: str, current_cookie: str | None) -> list[dict[str, Any]]:
    current_hash = None
    try: current_hash = hashlib.sha256(bytes.fromhex(current_cookie or "")).hexdigest()
    except ValueError: pass
    with _connect() as conn:
        rows = conn.execute("SELECT id,user_agent,ip,last_used_at,created_at FROM sessions WHERE user_id=? AND expires_at>? ORDER BY last_used_at DESC", (user_id,int(time.time()))).fetchall()
    return [{"id": row["id"], "userAgent": row["user_agent"] or "Unknown device", "ip": row["ip"], "lastUsedAt": row["last_used_at"], "createdAt": row["created_at"], "isCurrent": row["id"] == current_hash} for row in rows]


def revoke_session(user_id: str, session_id: str, current_cookie: str | None = None) -> bool:
    with _connect() as conn:
        cur = conn.execute("DELETE FROM sessions WHERE id=? AND user_id=?", (session_id,user_id))
        return cur.rowcount > 0


def revoke_other_sessions(user_id: str, current_cookie: str | None) -> None:
    current_hash = hashlib.sha256(bytes.fromhex(current_cookie)).hexdigest() if current_cookie else ""
    with _connect() as conn: conn.execute("DELETE FROM sessions WHERE user_id=? AND id<>?", (user_id,current_hash))


def preferences(user_id: str) -> dict[str, Any]:
    defaults = {"theme":"system","defaultPerturbation":"inhibition","defaultSignalScale":50,"defaultNetworkView":"seeds"}
    with _connect() as conn: row = conn.execute("SELECT * FROM user_preferences WHERE user_id=?", (user_id,)).fetchone()
    if not row: return defaults
    return {"theme":row["theme"],"defaultPerturbation":row["default_perturbation"],"defaultSignalScale":row["default_signal_scale"],"defaultNetworkView":row["default_network_view"]}


def save_preferences(user_id: str, values: dict[str, Any]) -> dict[str, Any]:
    if values.get("theme") not in {"system","light","dark"}: raise HTTPException(status_code=422, detail="Invalid theme.")
    if values.get("defaultPerturbation") not in {"knockout","inhibition","overexpression"}: raise HTTPException(status_code=422, detail="Invalid perturbation type.")
    if values.get("defaultNetworkView") not in {"seeds","full"}: raise HTTPException(status_code=422, detail="Invalid network view.")
    scale = values.get("defaultSignalScale")
    if type(scale) is not int or not 0 <= scale <= 100: raise HTTPException(status_code=422, detail="Signal scale must be between 0 and 100.")
    with _connect() as conn: conn.execute("INSERT INTO user_preferences(user_id,theme,default_perturbation,default_signal_scale,default_network_view,updated_at) VALUES(?,?,?,?,?,?) ON CONFLICT(user_id) DO UPDATE SET theme=excluded.theme,default_perturbation=excluded.default_perturbation,default_signal_scale=excluded.default_signal_scale,default_network_view=excluded.default_network_view,updated_at=excluded.updated_at", (user_id,values["theme"],values["defaultPerturbation"],scale,values["defaultNetworkView"],int(time.time())))
    return preferences(user_id)


def _send_email(recipient: str, subject: str, body: str) -> None:
    """Send via configured SMTP; log a token-free summary in local development."""
    host = os.environ.get("SMTP_HOST")
    sender = os.environ.get("SMTP_FROM_EMAIL") or os.environ.get("MAIL_FROM", "GenX <no-reply@localhost>")
    if not host:
        if os.environ.get("APP_ENV", "development").casefold() != "production":
            safe_body = re.sub(r"https?://\S+", "[private link omitted]", body)
            LOGGER.info("Development email to %s: %s\n%s", recipient, subject, safe_body)
        return
    message = EmailMessage()
    message["From"] = sender
    message["To"] = recipient
    message["Subject"] = subject
    message.set_content(body)
    port = int(os.environ.get("SMTP_PORT", "587"))
    username = os.environ.get("SMTP_USER") or os.environ.get("SMTP_USERNAME")
    password = os.environ.get("SMTP_PASSWORD")
    with smtplib.SMTP(host, port, timeout=15) as smtp:
        if os.environ.get("SMTP_USE_TLS", "true").casefold() == "true":
            smtp.starttls(context=ssl.create_default_context())
        if username:
            smtp.login(username, password or "")
        smtp.send_message(message)


def _try_send_email(recipient: str, subject: str, body: str) -> None:
    try:
        _send_email(recipient, subject, body)
    except Exception:
        # Delivery failures never reveal account existence or log token-bearing content.
        LOGGER.error("Authentication email delivery failed.")


def _issue_email_token(user_id: str, token_type: str, expires_in: int) -> str:
    token = secrets.token_urlsafe(32)
    now = int(time.time())
    with _connect() as conn:
        conn.execute("INSERT INTO email_tokens(id,user_id,type,token_hash,expires_at,created_at) VALUES(?,?,?,?,?,?)",
                     (str(uuid.uuid4()), user_id, token_type, hashlib.sha256(token.encode()).hexdigest(), now + expires_in, now))
    return token


def _mail_url(path: str, token: str) -> str:
    app_url = os.environ.get("APP_URL", "http://localhost:8000").rstrip("/")
    return f"{app_url}{path}?token={token}"


def _limit(action: str, request: Request, email: str | None, *, maximum: int = 5, window: int = 900) -> None:
    now = int(time.time())
    ip = request.client.host if request.client else "unknown"
    keys = {hashlib.sha256(f"ip:{ip}".encode()).hexdigest()}
    if email:
        keys.add(hashlib.sha256(f"email:{email}".encode()).hexdigest())
    with _connect() as conn:
        conn.execute("DELETE FROM auth_attempts WHERE created_at<?", (now - window,))
        exceeded = any(conn.execute("SELECT COUNT(*) AS attempt_count FROM auth_attempts WHERE action=? AND key_hash=? AND created_at>=?", (action, key, now - window)).fetchone()["attempt_count"] >= maximum for key in keys)
        if exceeded:
            raise HTTPException(status_code=429, detail="Too many attempts. Wait 15 minutes and try again.")
        conn.executemany("INSERT INTO auth_attempts(action,key_hash,created_at) VALUES(?,?,?)", [(action, key, now) for key in keys])


def _dummy_verify(password: str) -> None:
    global _DUMMY_HASH
    if _DUMMY_HASH is None:
        _DUMMY_HASH = _make_password_hash("GenX-dummy-password-never-used")
    _check_password(_DUMMY_HASH, password)


def create_account(name: str, email: str, institution: str | None, password: str) -> bool:
    """Create a user and verification email; false means an email already exists."""
    name = " ".join(name.split())
    if not name or len(name) > 120:
        raise HTTPException(status_code=422, detail="Enter your name (maximum 120 characters).")
    email = _normalize_email(email)
    institution = " ".join(institution.split()) if institution else None
    if institution and len(institution) > 160:
        raise HTTPException(status_code=422, detail="Institution must be 160 characters or fewer.")
    password_hash = _hash_password(password)
    now = int(time.time())
    try:
        with _connect() as conn:
            row = conn.execute("SELECT id FROM users WHERE email=?", (email,)).fetchone()
            if row:
                return False
            user_id = str(uuid.uuid4())
            conn.execute("INSERT INTO users(id,email,name,institution,password_hash,created_at,updated_at) VALUES(?,?,?,?,?,?,?)",
                         (user_id, email, name, institution, password_hash, now, now))
    except IntegrityError:
        return False
    token = _issue_email_token(user_id, "verify", 24 * 60 * 60)
    verify_url = _mail_url("/auth/verify", token)
    _try_send_email(email, "Verify your GenX email", f"Hello {name},\n\nVerify your email within 24 hours: {verify_url}\n")
    return True


def authenticate_user(email: str, password: str) -> dict[str, Any]:
    email = _normalize_email(email)
    with _connect() as conn:
        row = conn.execute("SELECT * FROM users WHERE email=?", (email,)).fetchone()
        if row is None:
            _dummy_verify(password)
            raise HTTPException(status_code=401, detail="Invalid email or password.")
        matches, needs_rehash = _check_password(row["password_hash"], password)
        if not matches:
            raise HTTPException(status_code=401, detail="Invalid email or password.")
        if needs_rehash:
            upgraded = _make_password_hash(password)
            conn.execute("UPDATE users SET password_hash=?,updated_at=? WHERE id=?", (upgraded, int(time.time()), row["id"]))
            row = conn.execute("SELECT * FROM users WHERE id=?", (row["id"],)).fetchone()
        return _user_dict(row)


def create_session(user: dict[str, Any], request: Request, remember: bool) -> tuple[str, int]:
    raw_id = secrets.token_bytes(32)
    cookie_id = raw_id.hex()
    session_id = hashlib.sha256(raw_id).hexdigest()
    now = int(time.time())
    expires = now + (30 * 86400 if remember else 86400)
    with _connect() as conn:
        prior_cookie = request.cookies.get("genx_session")
        if prior_cookie:
            try:
                prior_raw = bytes.fromhex(prior_cookie)
                if len(prior_raw) == 32:
                    conn.execute("DELETE FROM sessions WHERE id=?", (hashlib.sha256(prior_raw).hexdigest(),))
            except ValueError:
                pass
        conn.execute("INSERT INTO sessions(id,user_id,expires_at,created_at,last_used_at,user_agent,ip) VALUES(?,?,?,?,?,?,?)",
                     (session_id, user["id"], expires, now, now,
                      (request.headers.get("user-agent") or "")[:500], request.client.host if request.client else None))
    return cookie_id, expires


def get_session_user(cookie_id: str | None) -> dict[str, Any] | None:
    if not cookie_id:
        return None
    try:
        raw = bytes.fromhex(cookie_id)
        if len(raw) != 32:
            return None
    except ValueError:
        return None
    session_hash = hashlib.sha256(raw).hexdigest()
    now = int(time.time())
    with _connect() as conn:
        row = conn.execute("SELECT users.*,sessions.id AS session_id FROM sessions JOIN users ON users.id=sessions.user_id WHERE sessions.id=? AND sessions.expires_at>?", (session_hash, now)).fetchone()
        if not row:
            return None
        conn.execute("UPDATE sessions SET last_used_at=? WHERE id=?", (now, row["session_id"]))
        return _user_dict(row)


def delete_session(cookie_id: str | None) -> None:
    if not cookie_id:
        return
    try:
        raw = bytes.fromhex(cookie_id)
        if len(raw) == 32:
            with _connect() as conn:
                conn.execute("DELETE FROM sessions WHERE id=?", (hashlib.sha256(raw).hexdigest(),))
    except ValueError:
        return


def verify_email(token: str) -> bool:
    now = int(time.time())
    token_hash = hashlib.sha256(token.encode()).hexdigest()
    with _connect() as conn:
        conn.execute("BEGIN")
        row = conn.execute("SELECT user_id FROM email_tokens WHERE token_hash=? AND type='verify' AND used_at IS NULL AND expires_at>?", (token_hash, now)).fetchone()
        if not row:
            return False
        conn.execute("UPDATE users SET email_verified_at=?,updated_at=? WHERE id=?", (now, now, row["user_id"]))
        conn.execute("UPDATE email_tokens SET used_at=? WHERE user_id=? AND type='verify' AND used_at IS NULL", (now, row["user_id"]))
    return True


def resend_verification(email: str) -> None:
    try:
        email = _normalize_email(email)
    except HTTPException:
        return
    with _connect() as conn:
        user = conn.execute("SELECT * FROM users WHERE email=? AND email_verified_at IS NULL", (email,)).fetchone()
        if user:
            conn.execute("UPDATE email_tokens SET used_at=? WHERE user_id=? AND type='verify' AND used_at IS NULL", (int(time.time()), user["id"]))
    if not user:
        return
    token = _issue_email_token(user["id"], "verify", 24 * 60 * 60)
    link = _mail_url("/auth/verify", token)
    _try_send_email(email, "Verify your GenX email", f"Verify your email within 24 hours: {link}\n")


def forgot_password(email: str) -> None:
    try:
        email = _normalize_email(email)
    except HTTPException:
        return
    with _connect() as conn:
        user = conn.execute("SELECT * FROM users WHERE email=?", (email,)).fetchone()
        if not user:
            return
        now = int(time.time())
        conn.execute("UPDATE email_tokens SET used_at=? WHERE user_id=? AND type='reset' AND used_at IS NULL", (now, user["id"]))
    token = _issue_email_token(user["id"], "reset", 30 * 60)
    link = _mail_url("/auth/reset", token)
    _try_send_email(email, "Reset your GenX password", f"Reset your password within 30 minutes: {link}\n")


def reset_password(token: str, new_password: str) -> bool:
    token_hash = hashlib.sha256(token.encode()).hexdigest()
    now = int(time.time())
    with _connect() as conn:
        if not conn.execute("SELECT 1 FROM email_tokens WHERE token_hash=? AND type='reset' AND used_at IS NULL AND expires_at>?", (token_hash, now)).fetchone():
            return False
    password_hash = _hash_password(new_password)
    with _connect() as conn:
        conn.execute("BEGIN")
        now = int(time.time())
        row = conn.execute("SELECT user_id FROM email_tokens WHERE token_hash=? AND type='reset' AND used_at IS NULL AND expires_at>?", (token_hash, now)).fetchone()
        if not row:
            return False
        conn.execute("UPDATE users SET password_hash=?,updated_at=? WHERE id=?", (password_hash, now, row["user_id"]))
        conn.execute("UPDATE email_tokens SET used_at=? WHERE token_hash=?", (now, token_hash))
        conn.execute("DELETE FROM sessions WHERE user_id=?", (row["user_id"],))
        user = conn.execute("SELECT email,name FROM users WHERE id=?", (row["user_id"],)).fetchone()
    _try_send_email(user["email"], "Your GenX password was changed", "Your GenX password was changed. If you did not make this change, contact your administrator.\n")
    return True


def user_by_email(email: str) -> dict[str, Any] | None:
    with _connect() as conn:
        row = conn.execute("SELECT * FROM users WHERE email=?", (email,)).fetchone()
        return _user_dict(row) if row else None


def verify_user_password(user_id: str, password: str) -> bool:
    with _connect() as conn:
        row = conn.execute("SELECT password_hash FROM users WHERE id=?", (user_id,)).fetchone()
    return bool(row and _check_password(row["password_hash"], password)[0])


def admin_set_password(email: str, password: str) -> bool:
    password_hash = _hash_password(password)
    with _connect() as conn:
        cursor = conn.execute("UPDATE users SET password_hash=?,updated_at=? WHERE email=?", (password_hash, int(time.time()), _normalize_email(email)))
        if cursor.rowcount:
            conn.execute("DELETE FROM sessions WHERE user_id=(SELECT id FROM users WHERE email=?)", (_normalize_email(email),))
        return cursor.rowcount > 0


def admin_delete_user(email: str) -> bool:
    with _connect() as conn:
        cursor = conn.execute("DELETE FROM users WHERE email=?", (_normalize_email(email),))
        return cursor.rowcount > 0
