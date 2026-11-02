"""Administrative password and account commands. Run from the backend directory."""
from __future__ import annotations

import argparse
import getpass

import auth


def main() -> int:
    parser = argparse.ArgumentParser(description="Manage GenX user accounts.")
    commands = parser.add_subparsers(dest="command", required=True)
    password = commands.add_parser("set-password", help="Set a user's password and revoke their sessions")
    password.add_argument("email")
    deletion = commands.add_parser("delete-user", help="Delete a user and cascading session/token records")
    deletion.add_argument("email")
    args = parser.parse_args()
    auth.initialize_auth_store()

    if args.command == "set-password":
        first = getpass.getpass("New password (12+ characters): ")
        second = getpass.getpass("Confirm password: ")
        if first != second:
            parser.error("The passwords do not match.")
        if not auth.admin_set_password(args.email, first):
            parser.error("No account was found for that email.")
        print("Password updated; all existing sessions were revoked.")
        return 0

    confirmation = input(f"Delete account {args.email} and its stored sessions and tokens? [y/N] ").strip().lower()
    if confirmation != "y":
        print("No account was deleted.")
        return 1
    if not auth.admin_delete_user(args.email):
        parser.error("No account was found for that email.")
    print("Account and associated sessions and email tokens deleted.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
