"""仓库根目录加入 sys.path，使测试可以 ``import python.dynamics``。"""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
