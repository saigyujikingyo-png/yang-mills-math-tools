# 第十五轮复核与扩表工具　同一物理时间带的相对损失

**建议将下一次新增观测放在新旧时间方向的交叉上。** 负臂在同一批字母上无限加密，不能稳定解释扩表后每个带符号方向的真实损失。若改问最慢方向，原两盒的两把近端试词已经接近同字母全部线性过去的上限。能解释的总量是否足够，仍须用同一原分母检验。

## 可直接使用的结果

1. [扩表的相对检验](math_tools/handoffs/2026-12-03/past-loss/EXTEND.md) 给出固定门槛的精确 Schur 检验。对同一物理 h，先把新增列对旧时间表取真实 Gram 余项。若新增方向本身的损失始终有正下端，并且它与旧空间按双方损失归一后的最大交叉**平方可和**，则整张表的下端不会在扩表中消失。初表须有正下端。先测两端、再加中点和四分点，每次只用原 \(t_i+t_j\) 和 \(t_i+t_j+h\) 两层。原连续族没有验过这两个条件。
2. [负时间带的上端](math_tools/handoffs/2026-12-03/past-loss/BAND.md) 适用于任意正自伴真空转移，允许任意带符号系数。取 d 个单片字母，过去读 \(0,\ldots,-M\)，成本为实际同侧平方，目标损失为 \(D_h=\langle z,(I-P^h)z\rangle\)。令 \(k\ge4\) 为整数。在余维至多 \(d[k(\lceil\log_2 M\rceil+4)+2]\) 的子空间内，最优解释平方不超过
\[
        (1+M/h)(3-2\sqrt2)^{4k}\,D_h .
\]
例如 \(M=h=256\)，同一组 d 个位置上取 64 个时刻，若表满秩，则至少有 \(2d\) 个独立方向所在的整个子空间，解释比小于 \(9.78\times10^{-16}\)。[独立条件重抽](math_tools/handoffs/2026-12-03/past-loss/RESET.md) 若仍要求所有方向共同过四分之一，至少需要 \(2.55\times10^{14}\) 条臂。这是该设计的必要成本，不能据此否定真空谱隙或限制非线性新词。
3. [连续带](math_tools/handoffs/2026-12-03/past-loss/PHYSICAL.md) 对一个有同侧连续二矩、能量一矩有限的单片字母，给出除首项外相对解释特征值之和的显式上端，独立于时间点数和间距。[原热圆](math_tools/handoffs/2026-12-03/past-loss/FOLD.md) 另保留反向比，用两端平均后给出对应的计数限制。
4. [近端付过多少](math_tools/handoffs/2026-12-03/past-loss/RESET.md) 的式 (12) 仅用同一真空的前四矩和一个谱顶上端。用正的线性倾斜消掉前两把近端的响应，界住其余全部负时间平移的正交增量。原两盒 F 的两时间最大商方向，近端占同字母全部过去的解释比工作下端 99.8644% 和 99.9675%。[分开统计](math_tools/handoffs/2026-12-03/past-loss/DATA.md) 的同一方向全部过去相对真实损失只定位在 [.03591,.29067] 和 [.07679,.25953]。这两行都还不能判四分之一。
5. [删面及时间倾斜复核](math_tools/handoffs/2026-12-03/past-loss/CIRCLE.md) 保留对径、使用整圆一个标量分母，另给 17 个原作用面的局部读法。真空的 \(1-x\) 倾斜、异表比较及空间时间合表通过核对。[反向原子](math_tools/handoffs/2026-12-03/past-loss/FOLD.md) 在热圆将单边差变成负数。原四档 9216 帧均已读入，没有新增独立确认。原工作样本依赖整链平衡和相应旧纯度，不能把所有口径联合使用。

## 复算和交接

在本次发行包根目录运行，或在含相同输入的项目根运行。Python 3、NumPy、SciPy 用于七份报告，另需 Lean 和支持 C++17 的 G++ 才能做下列形式核验与种子重放。检查器不改原档，构建只用临时目录。

~~~sh
p=math_tools/handoffs/2026-12-03/past-loss
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --lean --fixture
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --replay --jobs 3
~~~

[来源及复核范围](math_tools/handoffs/2026-12-03/past-loss/AUDIT.md) · [输入指纹](math_tools/handoffs/2026-12-03/past-loss/inputs.json) · [Lean 标量](math_tools/handoffs/2026-12-03/past-loss/PastLoss.lean) · [两个原盒和两个八层圆](math_tools/handoffs/2026-12-03/past-loss/DATA.md)。手稿属于项目内研究推导，未经过独立同行评审。没有得到各向同性物理长时的共同正下端。
