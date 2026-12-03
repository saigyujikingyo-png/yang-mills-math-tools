# 固定三片的低成本测量

[推导](../../../../scalar/shear_arm_gram.md) · [程序](../../../../scalar/shear_arm_gram.py) · [结果](shear_arm_gram.json) · [上游公开发行](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/whole-bridge-score-2026-12-03)

在根目录运行 `OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.shear_arm_gram`，需要 Python 和 NumPy。程序逐项核对加性得分、六步圆群闭合差、奇偶阶正收缩补全，重读旧 1,152 帧的三词奇偶类成本。上游 6382dc47 另由主控下载并复算 22 项和 12 条 Lean 算术。新谱矩证明为纸面推导。

一次只选一个方向，保留完整的中央得分和时间链接。单臂更新若使用一般确定扫描，建议一次正序加一次反序组成正核。预先固定系数后用留出数据的原线性行，带噪伪逆仅供探索。原外弧热修正随三片权自动保留。未新增原 Wilson 内臂路径，不能靠本卡直接认定整桥余量。12 月 3 日沿用同轮资料扫描并核对 [Lüscher–Weisz](https://arxiv.org/abs/hep-lat/0108014) 的子格积分背景。
