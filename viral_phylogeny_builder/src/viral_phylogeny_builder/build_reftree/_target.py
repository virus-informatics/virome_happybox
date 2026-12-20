# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: Copyright 2026 Junna Kawasaki & Jumpei Ito

"""Target validation and output paths for reference tree construction."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from viral_phylogeny_builder._commands import BUILD_REFTREE_COMMAND
from viral_phylogeny_builder._pipeline import (
    validate_taxon_name,
    validate_virus_family,
)


@dataclass(frozen=True)
class ReftreeTarget:
    virus_family: str | None = None
    virus_genus: str | None = None

    def __post_init__(self) -> None:
        if (self.virus_family is None) == (self.virus_genus is None):
            raise ValueError("Specify exactly one of virus_family or virus_genus")
        if self.virus_family is not None:
            validate_virus_family(self.virus_family)
        if self.virus_genus is not None:
            validate_taxon_name(self.virus_genus, rank="genus")

    @property
    def name(self) -> str:
        if self.virus_genus is not None:
            return self.virus_genus
        assert self.virus_family is not None  # enforced by __post_init__
        return self.virus_family

    @property
    def rank(self) -> str:
        return "genus" if self.virus_genus is not None else "family"

    def workdir(self, output_dir: Path, subcommand: str) -> Path:
        return output_dir / BUILD_REFTREE_COMMAND / subcommand / self.rank / self.name
