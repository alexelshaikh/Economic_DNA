# Interactive DNA Storage Cost Explorer

The Streamlit app explores archive costs, deployment years, break-even synthesis
prices, sensitivity and uncertainty using the same `economic_dna` calculations
as the revised paper. It supports workload presets, editable prices, custom
storage, URL parameters and chart/data downloads. Calculations run on the server.

The default DNA inputs use the corrected 12-observation synthesis fit and the
78-observation NHGRI log sequencing fit from `assumptions.yaml`: annual declines
15.5557% and 53.5471%, respectively. Research-only fitting uses SciPy; serving the
app does not. See [scientific corrections](../docs/scientific-corrections.md).
Existing shared URLs retain their explicitly supplied scenario parameters;
opening the app without parameter overrides uses the corrected defaults.

## Local use and configuration

From the repository root, in a Python 3.13 virtual environment:

```bash
python -m pip install -r website/requirements.txt
python -m streamlit run website/app.py
```

Open `http://localhost:8501`. The root `streamlit_app.py` is a compatibility
launcher. Run from the repository root so Streamlit reads
`.streamlit/config.toml`. A regression test keeps the local theme and
`website/config.toml` in sync.

### Trying the calculator

1. Open **Inputs** on a phone or use the desktop sidebar. Set the workload
   and choose the technologies to compare. **Example scenarios** changes the
   workload while keeping your price edits.
2. Choose **Edit** beside a technology or the pencil on its cost card to
   adjust prices and annual declines. The advanced checkbox reveals base
   years and replacement intervals. You can edit any technology, including
   **Custom**, before selecting it. **Modified** marks changes from the paper
   baseline. The sidebar reflects current edits and the cards reflect the
   last calculation.
3. Choose **Update charts**. The cards rank total lifecycle costs for the
   calculated period. A positive discount rate ranks by present value.
   The cost composition chart always uses undiscounted amounts.
4. Switch tabs to explore deployment dates and sensitivity. **Copy link**
   shares the last calculated scenario, including any custom name and prices
   in the URL. A theme change can send pending values to the server, but the
   charts and shared scenario only change after a successful calculation.

The six tabs keep their charts mounted for local navigation. Changing
uncertainty or the sensitivity range reruns only the affected Streamlit
fragment. Plots use a small explicit template, and one browser handler
exports the current view of each chart. CSV files are built on request.

### Legal notices and privacy

The footer opens the Impressum and Privacy Policy in place. Direct links
work independently of the calculator, including before a calculation.

| Notice | English | Deutsch |
|---|---|---|
| Impressum | [Legal notice](http://127.0.0.1:8501/?notice=impressum) | [Impressum](http://127.0.0.1:8501/?notice=impressum&lang=de) |
| Privacy | [Privacy Policy](http://127.0.0.1:8501/?notice=privacy) | [Datenschutzerklärung](http://127.0.0.1:8501/?notice=privacy&lang=de) |

Both notices use the operator's [published contact details](https://el-shaikh.com/legal-notice.html)
in `_legal_notice` in `app.py`. These details, including the postal address,
will be public in any published source. Update both languages in
[`assets/impressum.html`](assets/impressum.html) and
[`assets/privacy.html`](assets/privacy.html) if the operator or site changes.
The [portfolio privacy notice](https://el-shaikh.com/privacy.html) describes
the same mailbox but a different website and contact form.

When reviewing the notice for a deployment, check the following.

- The calculator puts submitted scenario fields, including unselected Custom
  inputs, in the URL. Avoid logging full query strings. The sample Caddy
  configuration does not enable HTTP access logging. Confirm retention in
  the active proxy, system journal, backups and hosting contract. Shared
  web hosting log periods may differ from those for a self-managed VPS.
- Confirm the [STRATO data processing agreement](https://www.strato.de/agb/avv/),
  subprocessors, processing locations and any applicable transfer safeguards.
  Review the legitimate interests and the retention criteria for each purpose
  under [GDPR Articles 6, 13 and 21](https://eur-lex.europa.eu/eli/reg/2016/679/oj/eng).
- Streamlit's first-party security cookie, local interface storage, and
  device settings are described in the notice. With each Streamlit update,
  recheck browser storage and network traffic. Review strict necessity under
  [§ 25 TDDDG](https://www.gesetze-im-internet.de/ttdsg/__25.html) before
  adding or changing device access. Usage reporting is off in both configs.
- The default reconnection window is 120 seconds. Scenario cache entries
  expire after 600 seconds. Expiration prevents reuse, while removal from
  memory can occur later. Keep the notice in sync with any overrides.

### Configuration

Prices and provenance are in `assumptions.yaml`; restart after edits. Workload
presets do not replace edited price assumptions. The app needs no credentials or
persistent database. A plain `.env` is not automatically read by native Python:
use exported `STREAMLIT_*` variables or the systemd EnvironmentFile. Compose uses
`website/.env` for APP_DOMAIN/APP_PORT interpolation. Do not commit secrets.
[Streamlit configuration reference](https://docs.streamlit.io/develop/api-reference/configuration/config.toml).

## Native Ubuntu VPS (preferred)

Native Python remains the recommended path for the existing STRATO 1-vCPU/1-GB
server. Nothing in this repository automatically alters that server. Python
3.13.2 is locally tested; the commands below use Ubuntu 24.04's Python 3.12 as a
dependency-compatible alternative that still requires server validation. If your
server already provides Python 3.13, use `python3.13` for venv creation. Keep the
existing working deployment until the candidate passes checks.

Install system packages and create a dedicated service account:

```bash
sudo apt update
sudo apt install git python3-venv python3-pip ca-certificates curl caddy
sudo useradd --system --create-home --home-dir /srv/economic-dna --shell /usr/sbin/nologin economic-dna
sudo install -d -o economic-dna -g economic-dna /srv/economic-dna/releases
```

After the reviewed consolidated commit has been made available, set REVIEWED_REF
to its commit SHA (the current remote master does not yet contain this layout):

```bash
REVIEWED_REF=<reviewed-commit-sha>
RELEASE=/srv/economic-dna/releases/$REVIEWED_REF
sudo -u economic-dna git clone https://github.com/alexelshaikh/Economic_DNA "$RELEASE"
sudo -u economic-dna git -C "$RELEASE" checkout --detach "$REVIEWED_REF"
sudo -u economic-dna python3 -m venv "$RELEASE/.venv"
sudo -u economic-dna "$RELEASE/.venv/bin/python" -m pip install -r "$RELEASE/website/requirements.txt"
cd "$RELEASE"
sudo -u economic-dna .venv/bin/python -m streamlit run website/app.py --server.address=127.0.0.1 --server.port=8501
```

In another terminal run `curl -f http://127.0.0.1:8501/_stcore/health`. Use an SSH
forward (`ssh -L 8501:127.0.0.1:8501 user@server`) for browser testing before HTTPS.
Stop the manual process with Ctrl-C. The service sample assumes the conventional
`/srv/economic-dna/current` symlink; replace paths and account consistently if
using a different installation directory.

```bash
sudo ln -s "$RELEASE" /srv/economic-dna/current
sudo cp website/deployment/economic-dna.service /etc/systemd/system/
sudo systemctl daemon-reload
sudo systemctl enable --now economic-dna
sudo systemctl status economic-dna
sudo journalctl -u economic-dna -f
```

`enable` starts the service after reboot; `Restart=on-failure` handles failures.
Optional environment overrides belong in `/etc/economic-dna.env` as `NAME=value`;
no file is required by default. Use mode 600 if it contains secrets.

For the domain, point its A record at the VPS IPv4 address; add AAAA only when
IPv6 routing works. Replace `example.org` in `deployment/Caddyfile.native` with
your domain and integrate that site block into `/etc/caddy/Caddyfile`. Preserve
other existing sites. Validate and reload:

```bash
sudo caddy validate --config /etc/caddy/Caddyfile
sudo systemctl enable --now caddy
sudo systemctl reload caddy
curl -f https://YOUR_DOMAIN/_stcore/health
```

Allow inbound TCP 80/443 through the host/provider firewall; preserve SSH access.
UDP 443 is optional for HTTP/3. Keep port 8501 bound to loopback; do not open it
publicly. Caddy obtains/renews certificates and its reverse proxy supports
WebSocket upgrades without extra header rules. Test an actual browser session,
not only the health endpoint. [Caddy HTTPS setup](https://caddyserver.com/docs/quick-starts/reverse-proxy)
and [WebSocket proxy support](https://caddyserver.com/docs/caddyfile/directives/reverse_proxy).

### Updates and rollback

Create a new release directory at a reviewed commit using the same clone/venv
steps. Install and test there using port 8502; stop that test before switching.
Keep the old release and its environment for rollback. Then:

```bash
PREVIOUS=$(readlink -f /srv/economic-dna/current)
sudo ln -s "$RELEASE" /srv/economic-dna/current.next
sudo mv -Tf /srv/economic-dna/current.next /srv/economic-dna/current
sudo systemctl restart economic-dna
curl -f http://127.0.0.1:8501/_stcore/health
# If validation fails, restore the saved previous release:
sudo ln -s "$PREVIOUS" /srv/economic-dna/current.previous
sudo mv -Tf /srv/economic-dna/current.previous /srv/economic-dna/current
sudo systemctl restart economic-dna
```

Run the rollback lines only if needed. Record PREVIOUS before ending the shell.
No database migration or app-data volume is needed. Retain custom environment
and proxy settings outside versioned release directories.

## Docker alternative

The image uses the existing Python 3.13 base and unchanged thread, watcher and
WebSocket-compression settings. It runs as a non-root user. From the repo root:

```bash
cp website/.env.example website/.env
# Edit APP_DOMAIN for public HTTPS; APP_PORT defaults to 8501.
docker compose -f website/compose.yaml config --quiet
docker compose -f website/compose.yaml up -d --build
curl -f http://127.0.0.1:8501/_stcore/health
docker compose -f website/compose.yaml logs -f app
docker compose -f website/compose.yaml ps
```

This starts only the app, bound to host loopback. You can use a native Caddy
proxy in front of it. Alternatively, after configuring DNS and APP_DOMAIN:

```bash
docker compose -f website/compose.yaml --profile production up -d --build
docker compose -f website/compose.yaml --profile production logs -f
```

The production profile adds Caddy and persistent `caddy_data`/`caddy_config`
volumes for certificates/configuration. The app requires no persistent volume.
Use either native Caddy or container Caddy on ports 80/443, not both. No Docker
memory-overhead claim has been measured.

After checking out a reviewed update:

```bash
docker compose -f website/compose.yaml --profile production up -d --build
docker compose -f website/compose.yaml restart app
docker compose -f website/compose.yaml --profile production down
```

Use the profile only if you enabled container Caddy. Do not use `down -v` if you
want to retain certificate volumes. For rollback, keep the old commit and a
locally tagged old image before rebuilding (`docker tag economic-dna-web
economic-dna-web:previous`); restore the previous source/config and rebuild, or
retag the old image and use `up -d --no-build`. Keep the Compose project name
stable across release paths to retain the same proxy volumes.

## Checks and troubleshooting

```bash
python -m pip install -r requirements-dev.txt
python -m unittest discover -v
python -m playwright install chromium
python website/scripts/browser_check.py
python website/scripts/browser_navigation_check.py
```

The checks accept `--url`, `--output`, and `--channel msedge` for an installed Edge
browser. Kaleido is a development dependency for server-side chart-export tests;
normal website image downloads use the existing browser export path.

- Missing module: activate the intended venv and install website requirements.
- Missing style/theme: run from the repo root; check `.streamlit/config.toml` and
  `website/assets/`. Do not upgrade Streamlit independently: form helpers target
  the pinned 1.63 markup.
- 502 or disconnected session: check systemd/container logs, local health,
  DNS and the proxy's WebSocket path. Do not disable CORS/XSRF as a workaround.
- Price edits not reflected: restart the process to reload `assumptions.yaml`.
- For memory pressure, capture logs and the workload size, retention period and
  number of simultaneous sessions. A full calculation prepares every tab.

Windows native startup and browser checks are recorded in
[the Phase 1 review](../docs/phase1-review.md). Ubuntu/systemd/Caddy and a running
Docker image must still be verified on an appropriate test host before rollout.
