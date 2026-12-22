from __future__ import annotations

from pathlib import Path

import tools.generate_m2l_order4_kernel as generator


def test_generated_m2l_order4_kernels_are_current() -> None:
    root = Path(__file__).resolve().parents[3]
    for output, text in (
        (generator.OUTPUT, generator.generate()),
        (generator.OUTPUT_AVX512, generator.generate_avx512()),
    ):
        assert (root / output).read_text(encoding="utf-8") == text, (
            f"{output}: run tools/generate_m2l_order4_kernel.py"
        )
