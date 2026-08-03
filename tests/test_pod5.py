from datetime import datetime, timezone
from pathlib import Path
from uuid import UUID

import pytest

from nanocheck.scanners import scan_pod5


pod5 = pytest.importorskip("pod5")
np = pytest.importorskip("numpy")


def test_pod5_extracts_read_and_run_metadata(tmp_path: Path) -> None:
    path = tmp_path / "reads.pod5"
    run_info = pod5.RunInfo(
        acquisition_id="acquisition-1",
        acquisition_start_time=datetime(2026, 1, 1, tzinfo=timezone.utc),
        adc_max=2047,
        adc_min=-2048,
        context_tags={},
        experiment_name="experiment-1",
        flow_cell_id="FLOW1",
        flow_cell_product_code="FLO-MIN114",
        protocol_name="sequencing",
        protocol_run_id="run-1",
        protocol_start_time=datetime(2026, 1, 1, tzinfo=timezone.utc),
        sample_id="sample-1",
        sample_rate=5000,
        sequencing_kit="KIT1",
        sequencer_position="MN1",
        sequencer_position_type="MinION",
        software="MinKNOW",
        system_name="system-1",
        system_type="MinION",
        tracking_id={},
    )
    read_id = UUID("00000000-0000-0000-0000-000000000001")
    read = pod5.Read(
        read_id=read_id,
        pore=pod5.Pore(channel=1, well=1, pore_type="not_set"),
        calibration=pod5.Calibration(offset=0.0, scale=1.0),
        read_number=1,
        start_sample=0,
        median_before=100.0,
        end_reason=pod5.EndReason(pod5.EndReasonEnum.UNKNOWN, False),
        run_info=run_info,
        signal=np.array([1, 2, 3], dtype=np.int16),
    )
    with pod5.Writer(path) as writer:
        writer.add_read(read)

    result = scan_pod5(path)

    assert result.complete
    assert result.read_ids == {str(read_id)}
    assert result.metadata["run_id"] == {"run-1"}
    assert result.metadata["flow_cell_id"] == {"FLOW1"}
