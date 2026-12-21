# Shared Borrowing Studio

The invited instance runs independently from the owner's Studio, using the same
analysis engines and examples. Its assistant is fixed by the host to
`gpt-5.6-sol`, reasoning `high`, through the host's existing ChatGPT subscription
login. Visitors do not provide API keys or OpenAI credentials.

## Access and data

The public HTTPS route is `/borrowing/`. Opening it without an invitation shows
only the entrance page. A link ending in `#invite=…` exchanges that invitation
for a signed, Secure, HttpOnly, SameSite=Strict cookie valid for 30 days. The
fragment is removed before the studio opens and is never sent in request URLs.
Forward invitations only to intended research collaborators.

Every browser gets a distinct cookie and Shiny sessions. HTTP resources,
WebSockets, uploads and downloads require authentication; uploads and downloads
also belong to the browser that opened the corresponding Shiny session. Reloading
starts a fresh in-memory session. Approved run artifacts remain on the host.

The shared run directory is `/Volumes/T7/BorrowingStudio/data/shared/runs`; the
private instance's data directory is separate. Approved analysis plans still
require the visitor's name. One shared analysis runs at a time, with at most two
engine workers; at most two assistant calls run concurrently. Host subscription
limits still apply. The subscription adapter disables command execution, apps,
plugins, browsing and inherited API overrides.

HTTP uploads are limited to 10 MB. Converted upload data and CLI temporary files
stay under `data/shared/tmp`. Converted data are removed after the browser session
ends and its active analyses finish; the launcher removes leftovers before the
next start. Approved run artifacts are retained separately. Graceful shutdown
terminates detached assistant subprocesses as well as the web service.

## Mac mini deployment

- Source: branch `codex/advisor-share`, based on the deployed Studio release.
- Release pointer: `/Volumes/T7/BorrowingStudio/shared-current` (independent of `current`).
- Launcher: `/Volumes/T7/BorrowingStudio/share/start.py`, copied from `deploy/share/start.py`.
- launchd: `com.stevegao.borrowing-studio-share`.
- Local port: allocated by `portreg claim borrowing-studio-share`; the launcher reads the registry.
- Config: `~/.config/borrowing-studio-share/config.json`, mode 0600. Fields:
  `origin` (HTTPS origin without trailing slash), `invite_key` and `cookie_key`
  (independent `secrets.token_urlsafe(32)` values), `model`, `effort`.
- Logs: `/Volumes/T7/BorrowingStudio/logs/shared-studio.log`, rotated at 10 MB.
- The launcher enforces a single process with `~/.cache/borrowing-studio-share.lock`.

## Version tracking

`/Volumes/T7/BorrowingStudio/share/deployment.json` records the exact shared commit,
the private release commit used as its base, the deployment time, model settings
and validation evidence. It contains no invitation credentials. Previous manifests
are retained in `share/history/` before replacing the active record.

Run `python3 /Volumes/T7/BorrowingStudio/share/status.py` (copied from
`deploy/share/status.py`) before changing either release. It compares the live
private commit with the recorded shared base, checks the shared release against
its record, and lists private commits missing from the shared base. A difference
means the shared version needs review; it does not trigger an automatic upgrade.

For a shared update: select the intended private release, integrate its changes
with the sharing layer, test, create a separate release, switch `shared-current`,
restart the shared service, verify HTTPS + assistant + downloads, then archive
the old manifest and write the new record. Never repoint `current` as part of a
shared deployment. Private and shared run directories remain independent.

The public route uses Tailscale Funnel's existing HTTPS listener, adding only the
`/borrowing` handler. Existing listeners and root handlers are preserved. The
proxy target must retain the `/borrowing` prefix. The underlying Python server
binds only to `127.0.0.1`.

To rotate access, replace **both** invitation and cookie keys with new random
values in the private config and restart the shared launchd service. This revokes
existing invitation links and cookies. Do not put the keys or full invitation
URLs into Git, access logs, screenshots, or public documentation.

To stop sharing, disable only the `/borrowing` Funnel handler and boot out only
`com.stevegao.borrowing-studio-share`. The private Studio remains independent.

## Checks

`pytest tests/test_share_access.py tests/test_subscription_adapters.py tests/test_studio_support.py`
covers the access gate, per-browser downloads, model selection and concurrency,
along with existing subscription and Studio behavior. Browser verification must
also cover the deployed HTTPS path, a real Shiny WebSocket, analysis confirmation,
assistant reply and result download.
