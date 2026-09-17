"""Named `GreParams` protocol variants, and the result of building one end to end."""

import pathlib
from dataclasses import dataclass

import pypulseq as pp

from ex_vivo_gre_pulseq.seq_analysis import Acquisition
from ex_vivo_gre_pulseq.sequence import GreParams

VARIANTS: dict[str, GreParams] = {
    "default": GreParams(),
    "small": GreParams(phase_fov_m=0.024, partition_fov_m=0.024, num_segments=2),
    "even_echoes": GreParams(
        phase_fov_m=0.024, partition_fov_m=0.024, num_segments=2, echoes_per_tr=2
    ),
    "segments6": GreParams(phase_fov_m=0.024, partition_fov_m=0.024, num_segments=6),
    "matrix8": GreParams(min_resolution_m=0.025, num_segments=2),
    "bw70": GreParams(
        phase_fov_m=0.024, partition_fov_m=0.024, num_segments=2, readout_bw_hzperpix=70
    ),
}


@dataclass(frozen=True)
class ProtocolRun:
    """The segments, files, and analysis produced for one named variant."""

    name: str
    params: GreParams
    paths: tuple[pathlib.Path, ...]
    sequences: tuple[pp.Sequence, ...]
    analysis: Acquisition
