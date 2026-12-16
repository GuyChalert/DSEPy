# DSEPy-plus findings (newest § on top, simple words)

## §1 CloudCompare 2.14.0 install (2026-12-17)
- Latest stable = 2.14.0 (2026-12-13). winget only has 2.13.2, so it does not give the latest.
- The Windows installer `CloudCompare_v2.14.0_setup_x64.exe` (MD5 43D5B2A80CCA4D308991DD3B10807E7A, checked) is
  Inno Setup; its Python plugin is an optional component. It installs into Program Files, so it needs an
  administrator prompt (UAC), which unattended sessions must never raise. `innoextract` 1.9 cannot unpack this
  Inno version. The 7z archive download answered 403. The user installs it by hand (tick "Python plugin").
- Downloaded installer kept in `%LOCALAPPDATA%\cc-dl\`.
