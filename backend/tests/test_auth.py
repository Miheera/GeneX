from __future__ import annotations

import hashlib
import re
import sqlite3
from types import SimpleNamespace
from http.cookies import SimpleCookie

import pytest
from fastapi import HTTPException, Response

import auth
import main


@pytest.fixture
def auth_db(tmp_path, monkeypatch):
    monkeypatch.delenv("DATABASE_URL", raising=False)
    monkeypatch.setenv("GENX_AUTH_DATA_DIR", str(tmp_path))
    monkeypatch.setenv("APP_ENV", "test")
    monkeypatch.setenv("COOKIE_SECURE", "true")
    auth.initialize_auth_store()
    monkeypatch.setattr(auth, "_try_send_email", lambda *args, **kwargs: None)
    return tmp_path / "accounts.sqlite3"


def request_stub(ip="127.0.0.1", cookies=None):
    return SimpleNamespace(
        client=SimpleNamespace(host=ip),
        headers={"user-agent": "pytest"},
        cookies=cookies or {},
    )


def new_user():
    assert auth.create_account("Ada Lovelace", "ADA@Example.ORG", "Research Institute", "A-unique-password-345")
    return auth.user_by_email("ada@example.org")


def test_signup_duplicate_and_login_generic(auth_db):
    user = new_user()
    assert user["email"] == "ada@example.org"
    assert user["name"] == "Ada Lovelace"
    assert user["institution"] == "Research Institute"
    assert user["emailVerified"] is False
    assert auth.create_account("Other Name", "ada@example.org", None, "Another-unique-password-678") is False
    assert auth.authenticate_user("ada@example.org", "A-unique-password-345")["id"] == user["id"]
    with pytest.raises(HTTPException) as error:
        auth.authenticate_user("ada@example.org", "wrong-password-123")
    assert error.value.status_code == 401
    assert error.value.detail == "Invalid email or password."


def test_session_cookie_hash_logout_and_flags(auth_db):
    user = new_user()
    raw_id, expires = auth.create_session(user, request_stub(), remember=True)
    assert auth.get_session_user(raw_id)["id"] == user["id"]
    with sqlite3.connect(auth_db) as db:
        stored = db.execute("SELECT id FROM sessions").fetchone()[0]
    assert stored == hashlib.sha256(bytes.fromhex(raw_id)).hexdigest()
    response = Response()
    main._set_session_cookie(response, raw_id, expires, True)
    cookie = SimpleCookie(); cookie.load(response.headers["set-cookie"])
    morsel = cookie["genx_session"]
    assert morsel["httponly"]
    assert morsel["secure"]
    assert morsel["samesite"] == "lax"
    assert morsel["path"] == "/"
    assert morsel["max-age"]
    auth.delete_session(raw_id)
    assert auth.get_session_user(raw_id) is None


def test_reset_token_single_use_and_revokes_sessions(auth_db, monkeypatch):
    user = new_user()
    raw_id, _ = auth.create_session(user, request_stub(), remember=False)
    sent = []
    monkeypatch.setattr(auth, "_try_send_email", lambda recipient, subject, body: sent.append(body))
    auth.forgot_password(user["email"])
    token = re.search(r"[?&]token=([A-Za-z0-9_-]+)", sent[-1]).group(1)
    with sqlite3.connect(auth_db) as db:
        stored = db.execute("SELECT token_hash FROM email_tokens WHERE type='reset'").fetchone()[0]
    assert stored == hashlib.sha256(token.encode()).hexdigest()
    assert auth.reset_password(token, "A-new-unique-password-901")
    assert auth.get_session_user(raw_id) is None
    assert auth.authenticate_user(user["email"], "A-new-unique-password-901")["id"] == user["id"]
    assert auth.reset_password(token, "Another-new-password-902") is False


def test_expired_reset_token_is_rejected(auth_db, monkeypatch):
    user = new_user()
    sent = []
    monkeypatch.setattr(auth, "_try_send_email", lambda recipient, subject, body: sent.append(body))
    auth.forgot_password(user["email"])
    token = re.search(r"[?&]token=([A-Za-z0-9_-]+)", sent[-1]).group(1)
    with sqlite3.connect(auth_db) as db:
        db.execute("UPDATE email_tokens SET expires_at=0 WHERE type='reset'")
    assert auth.reset_password(token, "A-new-unique-password-903") is False


def test_verify_token_single_use_and_user_sessions_are_isolated(auth_db):
    user_a = new_user()
    assert auth.create_account("Grace Hopper", "grace@example.org", None, "Grace-unique-password-432")
    user_b = auth.user_by_email("grace@example.org")
    session_a, _ = auth.create_session(user_a, request_stub("10.0.0.1"), False)
    session_b, _ = auth.create_session(user_b, request_stub("10.0.0.2"), False)
    assert auth.get_session_user(session_a)["id"] == user_a["id"]
    assert auth.get_session_user(session_b)["id"] == user_b["id"]
    token = auth._issue_email_token(user_a["id"], "verify", 86400)
    assert auth.verify_email(token) is True
    assert auth.verify_email(token) is False
    assert auth.user_by_email(user_a["email"])["emailVerified"] is True
    assert auth.get_session_user(session_b)["id"] == user_b["id"]


def test_ip_and_email_rate_limit(auth_db):
    request = request_stub("192.0.2.10")
    for _ in range(5):
        auth._limit("login", request, "person@example.org")
    with pytest.raises(HTTPException) as error:
        auth._limit("login", request, "person@example.org")
    assert error.value.status_code == 429




