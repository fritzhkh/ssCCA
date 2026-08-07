"""Stage 3: chemical-class scoring + significance test. See score.py for the implementation."""
from .score import *  # noqa: F401,F403
from .score import (run, score_dataset, class_statistics, integrated_class_statistics,
                    compute_class_score)  # noqa: F401
# Module-level settings that are read by name from outside this package.
from .score import (ANCHOR_SVD_SIGN, N_COMPONENTS, SKIP_CLASSES, CORR_METHOD,
                    HIGH_R_THRESHOLD, LOW_R_THRESHOLD, MWU_COMPARISONS,
                    MEMBER_SIG_ALPHA)  # noqa: F401
