"""Domain endpoint sub-clients for Genular."""

from .address import AddressEndpoint
from .cells import CellsEndpoint
from .cohort import CohortEndpoint
from .discovery import DiscoveryEndpoint
from .diseases import DiseasesEndpoint
from .ecosystem import EcosystemEndpoint
from .expression import ExpressionEndpoint
from .genes import GenesEndpoint
from .interactome import InteractomeEndpoint
from .pathways import PathwaysEndpoint
from .proteome import ProteomeEndpoint
from .system import SystemEndpoint
from .therapeutics import TherapeuticsEndpoint
from .tissues import TissuesEndpoint
from .vcd import VcdEndpoint

__all__ = [
    "AddressEndpoint",
    "CellsEndpoint",
    "CohortEndpoint",
    "DiscoveryEndpoint",
    "DiseasesEndpoint",
    "EcosystemEndpoint",
    "ExpressionEndpoint",
    "GenesEndpoint",
    "InteractomeEndpoint",
    "PathwaysEndpoint",
    "ProteomeEndpoint",
    "SystemEndpoint",
    "TherapeuticsEndpoint",
    "TissuesEndpoint",
    "VcdEndpoint",
]
