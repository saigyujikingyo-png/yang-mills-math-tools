# 第 27 轮资料侧　原面交叉成本、Casimir 电矩与多距离低能检验

2026 年 12 月 3 日。接[主控 radial-contrast](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d05c814a1d72ed42ef5374a7e218be6438cad5e7/research/radial-contrast-2026-12-03/math_tools/handoffs/2026-12-03/radial-contrast/README.md)和[工具侧 sector-cost](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/600ad6d320b40690fa607981b4cae2b5c1e845ca/research/sector-cost-2026-12-03/math_tools/handoffs/2026-12-03/sector-cost/README.md)。没有新增生产链。以下研究推导分两种极限使用。

## 固定格距，先取时间真空再扩空间

普通四维各向同性 SU(2)。[WILSON](WILSON.md) 核对私边、角平均，逐个导数阶保留两片原交叉，基本面逆矩常数从 79.75 降到 65 以下。\(2\le\beta\le3\)，原十二次面差 \(v\)，原三列 \(Pv,P^2v,P^3v\)，旧 \(Z_{421}v,Z_{421}Pv\) 不变。

|方向和用法|同一原三列的捕获平方下端|
|---|---:|
|任何方向，原校正三把中至少一把|\(1.0962\times10^{-25}\)|
|旧校正真漏向，三把中至少一把|\(3.6653\times10^{-25}\)|
|旧校正真漏向，三把按同系数合成|\(1.0995\times10^{-24}\)|

[合并与勘误](MERGE.md) 给单把、合成、缩短新词校正三种处理。无论哪种都不把空间捕获加到时间损失。未定有限盒起效大小。

[ELECTRIC](ELECTRIC.md) 核对虚拟逆矩、同边接触和面内 y 转移的 Casimir 代换。正交换子型与棋盘换号将五邻逐项上端缩为两倍对角。六钉条件积分给正端范数小于 21。逐个幂使用自身格距费用，\(\beta\ge2.18\times10^{15}\) 足以启动大耦合分支；旧充分门槛约 \(2.70\times10^{127}\)。这两个门槛都远离常用生产点。时间奇偶多项式各在半圆上应用 Jensen，保留带内质量至少 \(1/(4\cdot4^d)\)。固定最晚格步 d 的显式指数下端仍随 d 增大衰失。

## 物理分离配对先行，随后才扩大表

[SCALES](SCALES.md) 对同一圈表读取 \(C_b=C(bT,0)\)，也可在时间 T 读空间位移 \(T\sqrt{b^2-1}\)。新三距离 \(C_1-2C_a+C_{a^2}\) 的归一壳乘子从零严格增加到一，零端为 \((a^2-1)^2 (TM)^2/4\) 的渐近等价。任意固定 m 给 \(2m+1\) 个距离，偶数 m 另有两臂平面 Laplace 导数反射平方。取 \(a=2\)，所有 m 的系数绝对和小于 8。有限格上的有符号平移行本身并不保证非负。

[RATE](RATE.md) 在无质量自由标量上核对最小份额。旧两距离损失乘 \(\log\log k\) 趋 \(\log 2\)，新固定 m 的损失为 \(\Theta((\log k)^{-2m})\)。若任意增大旧双距离的尺度比，取 \(a_k=\sqrt{\log k}\) 就能让无隙模型的最坏份额趋 1/2。固定几何不可省。工具侧独立得到旧双距离和两倍几何无穷乘积的相同主项。其固定 600ad6d3 版四位置小质量系数应为 \(9\log2/4\)，见[指标勘误与有理反例](MERGE.md)。

特别可先测 \(a=\sqrt2,m=2\)，五个距离倍率为 \(1,\sqrt2,2,2\sqrt2,4\)，系数为 \(1,-3,13/4,-3/2,1/4\)。直接用同一分母，系数绝对和为 9。十二圈表的最坏值如下，数字均为无质量对照。

|固定源|旧两位置 T、2T|新五位置 T 至 4T|
|---|---:|---:|
|标量点源|0.60958975|0.03593682|
|同场三阶 z 导数|0.96699911|0.47803124|

数值变小也会收紧可分辨的阈值，不能据此断言实际采样更容易。待证的是 Wilson 在同一指定物理真空、带全交叉且覆盖稠密源的无界表上仍有正下端。

## 复算与范围

解压后从根目录执行。依赖 Python 3、NumPy、SciPy、mpmath 和上游指定的 Lean。20 条本轮及 12 条主控 Lean 命题只核算术。斜反射、条件积分、极限与谱密度仍用正文证明。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/radial-window/check.py --full --lean
python3 -B math_tools/handoffs/2026-12-03/radial-window/radial.py --q 2 --m 2 --k 12 --l 3
python3 -B math_tools/handoffs/2026-12-03/radial-window/uniform.py
python3 -B math_tools/handoffs/2026-12-03/radial-window/electric.py
~~~

[复核范围与外部来源](AUDIT.md) · [原格工具卡](card.json) · [物理圈表卡](small-card.json) · [固定输入散列](inputs.sha256)
