# ex-vivo-gre-pulseq

A multi-echo 3D GRE Pulseq sequence for ex vivo imaging, written with pypulseq.
The sequence is written as several `.seq` files, one for each segment of
phase-encode lines.

## Usage

Write the `.seq` files to a directory (default: the current directory):

```bash
nix develop --command uv run ex-vivo-gre <out_dir>
```

Add `--plot` to plot the gradient spectrum of the first 10 s and the waveforms
of the first 1 s of each file.

## Review report

Write a self-contained HTML review report (default:
`ex-vivo-gre-report.html`) that summarizes the acquisition: protocol,
readout, echo times, timing, spoiling, and a few consistency checks, plus a
chart of k-space position against time and an echo/polarity table for the
four TR types that build up the interleaved echo train:

```bash
nix develop --command uv run ex-vivo-gre-report <out.html>
```

The report builds the sequence, writes and reads back its `.seq` files, and
analyzes the files the scanner would load, so the numbers reflect what is
actually written, not just the parameters. Generate it on two git branches
and compare the numbers to see what a change did to the protocol.

Pass `--<name> <value>` to report on a variant instead of the default
protocol, for one or more of `min-resolution-m`, `readout-fov-m`,
`phase-fov-m`, `partition-fov-m`, `readout-bw-hzperpix`, `echoes-per-tr`,
`num-segments`, `tr-s`, `flip-angle-deg`. For example:

```bash
nix develop --command uv run ex-vivo-gre-report <out.html> --echoes-per-tr 2
```
