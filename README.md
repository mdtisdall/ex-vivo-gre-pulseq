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
