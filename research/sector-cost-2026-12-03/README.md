# 第 27 轮工具侧　时间漏向的两笔成本与径向无隙检验

卡 sector-cost。承接主控 [radial-contrast 固定稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d05c814a1d72ed42ef5374a7e218be6438cad5e7/research/radial-contrast-2026-12-03/math_tools/handoffs/2026-12-03/radial-contrast/README.md)。本轮是条件推导、分数核算和可解对照，无新增 Wilson 样本。未建立指定相的共同物理质量下端。

## 给主控和分析侧

**原漏向有两笔成本可以同时省。** [ROOTS](math_tools/handoffs/2026-12-03/sector-cost/ROOTS.md) 给等距时间表的方向判据。旧表精确漏向和压缩时间转移的每个广义本征方向都对应根在单位区间的多项式。按两轴正谱分别作 Poisson 平均，负侧斜反射成本与同系数空间合成成本可各去一个表长 k。原三列用旧 \(Z_{421}\) 时只在证明中比较理想漏向，系数相对差小于 \(1.61\times10^{-75}\)。不更换实际读数。固定格距、普通各向同性四维 SU(2)、\(2\le\beta\le3\)，时间真空后三轴扩盒，原十二次词保持。仅新表用 24 次精确条件投影，旧漏向上三把中至少一把取回超过 \(1.13947\times10^{-26}\)，同系数合成超过 \(3.41843\times10^{-26}\)。两项择一。[COMMON](math_tools/handoffs/2026-12-03/sector-cost/COMMON.md) 的全方向公共尺规未经根限制仍超过 \(3.79821\times10^{-27}\)。常数以主控私边、反射和角平均输入为前提，最晚格步的指数衰失仍在。

**SECTOR (3) 成立，严格上端要保留零成本分支。** [SCALE](math_tools/handoffs/2026-12-03/sector-cost/SCALE.md) 的二维例子在每个非零成本方向都得到一，真正最坏值却是零。另给旧收益不超过指定门槛时的精确成本对偶、冻结旧系数的线性验收行。两实尺度在实方向可失效，混合至多两向或允许复方向时恢复公共值。[两个真实高斯热圆](math_tools/handoffs/2026-12-03/sector-cost/TORUS.md) 保留对径片和全部交叉。四列中最弱的一例，旧漏向同系数约 .000206，自由合成约 .469。空间捕获与向前损失分开。

**四位置和无穷位移的判据。** [RADIAL](math_tools/handoffs/2026-12-03/sector-cost/RADIAL.md) 用同一物理零角源、同一圈表，在 \(R_n=T\sqrt{4^n-1}\) 读取 \(C_n\)。四位置取 \(C_0-9C_1/4+3C_2/2-C_3/4\)，完整分母 \(C_0\)。推广后的无穷系数绝对和小于 8，取到 n=10 的相对尾小于 \(1.201\times10^{-14}\)。每种检验的全表下确界严格单调读取所覆盖谱底。单个有限格不预设径向正性。

[无质量自由标量](math_tools/handoffs/2026-12-03/sector-cost/ORDER.md) 的 k 圈最弱份额，原两位置乘 \(\log\log k\) 趋于 \(\log2\)，四位置为 \(\Theta(1/((\log k)^2\log\log k))\)，无穷版本的对数除以 \((\log\log k)^2\) 趋于 \(-1/(2\log2)\)。但四位置对 \(T\Delta=.1\) 的阈值仅约 .00574449，满足 \(M J(M)dM\) 且 J 非减的单源用前三千个任意半径仍至少 .0248606811。表长有限的假阳性仍然存在。优先审查 (15) 的零频端、(17) 同系数、有限旧表误差和 (13) 的无穷乘积下端。下一试验在同一真实最慢方向同时读 \(R_t,R_x,X,K^-,H_0\) 与所有校正交叉。不要把单个最慢方向的收益当作正交和。

## 复算与直接使用

从项目或解压根运行。需要 Python 3.10 以上及可选的固定版 Lean，主控上游的环境约定见[主卡](math_tools/handoffs/2026-12-03/sector-cost/../radial-contrast/README.md)。脚本只读输入，不联网、不写入新数据。

    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/sector-cost/check.py --lean
    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/sector-cost/check.py --lean --upstream

[scale.py](math_tools/handoffs/2026-12-03/sector-cost/scale.py) 的 row 收 A,N,E,K 或 A,C,U,R,E,J。后一种 E 为扣旧表前的原始交叉，前一种为扣后的未对称交叉。可传 p、bits 及 eta,mu,cost 以估算特定方向或未覆盖区域成本。返回可直接复核的 t、矩阵下端和有理混合上端。[stencil.py](math_tools/handoffs/2026-12-03/sector-cost/stencil.py) 的 row 取有限阶 d 或无穷乘积截止 m，另可给对称矩阵 rows 和阈值 eta。以字符串输入分数。共同分母可奇异，径向验收用矩阵序，零方向没有单独比值。进入卡片目录后可运行以下示例。

    echo '{"A":[[1,0],[0,1]],"N":[[1,0],[0,0]],"E":[[0,0],[1,0]],"K":[[1,0],[0,0]],"p":[0,1]}' | python3 -B scale.py row
    echo '{"d":1,"rows":[[[1]],[["1/4"]],[["1/16"]],[["1/64"]]],"eta":"135/256"}' | python3 -B stencil.py row
    echo '{"m":10}' | python3 -B stencil.py row

## 可核对的范围

[原包](https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/d05c814a1d72ed42ef5374a7e218be6438cad5e7/research/radial-contrast-2026-12-03/wilson-radial-contrast-2026-12-03.zip) SHA256 为 249edaed056f3878353858f227e89ae0e738fae690aea93e060a10b026b902b3。[225 个输入摘要](math_tools/handoffs/2026-12-03/sector-cost/inputs.json) 逐件核对。新包六份报告，四个接口测试及 [32 条 Lean 标量](math_tools/handoffs/2026-12-03/sector-cost/SectorCost.lean)。解析极限、矩阵最优性及 Wilson 动力学未在 Lean 中形式化。原稿 12 条 Lean 标量按原入口单独复算。

12 月 3 日公开扫描沿用 48 小时缓存 2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd。[SCALE](math_tools/handoffs/2026-12-03/sector-cost/SCALE.md) 只借半定规划的秩约束方法，并用实 Pauli 对照检查参数个数。[RADIAL](math_tools/handoffs/2026-12-03/sector-cost/RADIAL.md) 和 [ORDER](math_tools/handoffs/2026-12-03/sector-cost/ORDER.md) 分别核查 NIST 的 Bessel、Euler 乘积及正交多项式公式，并回到同一真实反射分母。没有迁入公司模型的未公开前提或外部质量假设。
