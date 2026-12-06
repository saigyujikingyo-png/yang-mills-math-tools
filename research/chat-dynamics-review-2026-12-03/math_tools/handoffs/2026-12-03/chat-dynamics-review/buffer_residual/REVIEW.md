# buffer-residual 独立审阅

审阅对象：2026-12-03 18:21 UTC 发布包；固定提交 **38498f08378e394d6977fdf4e2b2ea2caef7c9c8**。

范围：阅读全文 README、UNBOUNDED、SLAB、CUTOFF、DATA、DUAL，补读 AUDIT、PLAN、measure.json 及包内 face-tower/README。只核发布端点与少量独立代数；未重跑生产链、全部脚本、Lean 或上游完整场论证明。以下“稿件证明”与“独立核验”分开陈述。

## 一、结论和对既有建议的修订

**新包限制了“保持同一个很窄的几何支撑，只提高等时非线性次数”这条方案；没有否定非线性工具、增长物理宽度或真正经过时间传播的试词。**

应区分两个结论的方向：

1. **UNBOUNDED 给未解释量的正下界。** 固定源次数 D、保留固定正时间首段，在上游联合面表输入下，单 y 间隙的反射偶函数先作两格差所得闭空间，无论预测函数多复杂，都不能完全逼近目标。这允许某个新词读到正份额，不等于所有新词都没有响应。
2. **SLAB 给整个窄带捕获量的上界。** 对满足反射奇性、该轴零平移平均及归一物理动量紧性的同一缓冲目标，物理厚度趋零的中央等时带，连同全部联合非线性函数，也只能捕获趋零份额。这才直接限制靠提升等时次数取得统一正响应的计划。
3. **传播后的新列仍需单独分析。** P^b g 通常不再只依赖中央空间窄带。原局部词 g 的失败不能直接传给它；投影后的成本可能同时大幅下降，需要完整 Schur 补或文中 α 的控制。

这次的正数据支持“扣除两条旧时间列后，二次词确实能读到新信息”，但没有使晚态、扩盒和细化的共同正下界闭合。

## 二、UNBOUNDED 的精确准入范围

令原时间零的 G 是一个 y 间隙上的实、规范不变、关于间隙中面反射偶的平方可积函数；它可以联合读取两张边界的全部切向空间边及联接边。允许整个 x,z 平面及任意复杂的联合非线性。取

\[
{\cal A}=\overline{\{d_yG\}},\qquad d_y=(1-U_y^2)/2 .
\]

这个定义允许“先把一个间隙中的变量非线性组合，再作两格差”。“先作差，再将不同间隙的读数相乘”一般不在同一个空间 A 中；后者须用 SLAB。

源为有限但尾长不限的正时间表

\[
m=\sum_{j=1}^{D}\sum_{t\ge1}P^tF_{j,a_{jt}},\qquad
\sum_{j,t}\|a_{jt}\|^2=1,\qquad
\sum_{j,1\le t\le m_0}\|a_{jt}\|^2\ge\epsilon>0 .
\]

源次数 D、前缀长 m0、前缀占比 ε 固定。稿件给出对 β≥2、足够大偶 Ly 及横向周期一致的绝对和相对漏项下端。裸幂 H 的相对版本还保留指定裸轨迹和空间稀疏等限制；只控制系数的 l1 范数时，部分结论仅是绝对漏项，不能自动除以未知大小的源范数。

### 联合表依赖仍保留；物理缓冲版本尚未取得

论证使用 face-tower 所主张的下列输入：

- 目标范数的共同上、下端及有限正时间前缀控制；
- 联合 Stieltjes 矩阵表示及全表的变差/第一矩上界；
- 由正、负时间臂间隔至少两步产生的接触项消失和有符号交叉谱总质量零；
- 固定源次数下的逆步定义域、矩界与裸幂替换控制。

固定 D、有限前缀的联合估计在上游已有研究稿级推导，并非这里凭数据假设得到；但本次没有独立贯通全部上游证明。新包是在这些输入下放开预测端，自己也把结论写成依赖联合估计的推论。不能笼统说“联合表完全没有证明”，也不能把它描述成“任意来源、任意晚时间表都已得到统一漏项”。

关键数学结构是：目标频率函数为

\[
F(u)=\int\frac{d\mu(s)}{s+u},\qquad \int d\mu=0,
\]

其中 μ 有符号且有统一紧性；单间隙预测端的频率差则由正测度产生。若两者极限相同，令 u 趋无穷，正测度导数预算与 μ 的零总质量迫使两者为零，抵触目标范数下端。这个论证的导数符号和无穷远比较相容。

**整体平移到固定物理缓冲以后，t_min≈s/a→∞，固定 m0 的首段条件失效。** 只保留绝对谱矩上端，不能推出相对于变小目标范数的共同紧性。该缺口没有被“不限制预测次数”消除。

## 三、SLAB：这是更直接的空间限制

令 m 是中央时间片真空波，或有限热圆对径两片的条件预测。设 D=||m||²>0，m 关于中央 y 反射为奇，且 y 平移平均为零。令 Π 为宽 w 个键距的整个中央 y 带的条件投影，不读穿出带的边；所有横向位置与任意联合非线性均可读。记

\[
c=\operatorname{Re}\langle m,U_y m\rangle/D,\quad
K=\lfloor L/w\rfloor,\quad 1\le w\le L/2 .
\]

稿件得到

\[
q:=\frac{\|\Pi m\|^2}{D}
\le \min\left(1,\frac L K\sqrt{1-c_+^2}\right),
\qquad L/K\le2w .
\]

核心证明可核：奇带核使不相交平移的交叉项非正；循环 resolvent 减最小值后仍是正定核；有限群打包比较控制总和；优化 λ 给出 √(1−c²)。这里零频条件用于合法减去常数核，不能静默删掉目标的零频权重。

若旧、新预测空间 O⊂N 都在同一个带内，令 x、y 为其对原目标的解释比例。旧残差分母的新增份额

\[
\eta=(y-x)/(1-x)\le y\le q .
\]

这个转换不要求旧 Gram 具有良好条件数。它也不允许把含时间传播列的任意旧空间直接视为同带可测空间。

### 物理极限的条件

当 n(a)a→s>0：

- 归一物理动量紧性给 c→1，足以使固定格数宽度 w 的带失效。
- 一致归一物理动量二阶矩给 1−c=O(a²)，于是任何 wa→0 的带失效。
- 稿件另用任意固定数 k 个不交副本，证明仅有归一动量紧性也足以处理 wa→0，不需要统一二阶矩；此时需有足够物理空间放下 k 个副本，即沿极限 kw≤L。固定非零物理空间长度或扩盒满足这一要求。
- **指定 Wilson 裸源在该缓冲尺度的归一动量紧性，本包明确没有证明。** 未归一位移差趋零不足以替代它。若上游能给同相、非零范数的缓冲源强收敛，可重新审查能否由连续平移性支付该输入，但不能在这里自行视为已支付。

### 从上界得到的一个设计量级

这是本审阅对 SLAB 的直接推论，假设与上述结论完全相同。若 q≥η0>0，则

\[
1-c\ge \frac{\eta_0^2}{8w^2}.
\]

若另有归一物理动量二阶矩上界 K_phys²，使
1−c≤a²K_phys²/2，则

\[
\eta_0\le2waK_{\rm phys}.
\]

因此要保留指定正捕获份额，物理带宽至少须达到对应的正尺度。w 整除 L 时，因 L/K=w，常数 2 可去掉。这为增长带宽的实验提供必要量级，尚不是 Wilson 动力学下界。

## 四、CUTOFF 支付表示误差，尚未支付高阶动力学代价

对固定裸幂阶 j，原面残差 R 满足

\[
E\left|\sum_i a_i d_yR_i\right|^2
\le C_j e^{14\beta-N}\sum_i|a_i|^2,\qquad N\ge256\beta .
\]

这是全时空共同余项界，不先数非零位置对，优于只逐点逼近。它允许按照实际目标或实际旧残差的范数下端选择 N。若 A=Σ|a_i|²，目标平方范数 D0>0，希望向量相对误差≤ε，可取

\[
N\ge\max\{256\beta,\,
14\beta+\log(C_jA/(\epsilon^2D_0))\}.
\]

**D0 必须与待比较的对象一致。** 用完整源范数代替旧残差范数，会错误减少误差预算。

独立核过 Lagrange 分母恒等式及其和界，N=0,…,31 一致。稿件的尾部估计次序也相容：N≥256β 使 5e³β/l<2/5；双臂和真实接触各付后，最大指数为 e^(14β−N)。

但插值次数 N≈β 增长时，插值组合自身的谱质量、逆矩常数、条件数未获统一控制。**不能把固定 D 的面表或 UNBOUNDED 常数直接用于这个增长阶表。** 这是新的表达精度工具，未给实际传播态的统一正余量。

## 五、新信号的实际含义

新档：β=2.299188，6³×132，32 条全新外链，每链 56 帧，合计 1,792 帧。训练使用旧 64 条六盒链。目标 m=P²p，g=F1/4。

主要几何只在法向取 kx=0，原面内两个方向未作零模投影；这不是完整三维静止源，更不能据此声明零动量全通道覆盖。

主检验旧空间为 O=span{p,Pp}。文中使用等价、预先缩放的列阵
(p,32(P−0.04)p)。新增等时 g 对旧残差有负向配对，平方增益不依赖该符号。

|几何及旧空间|新列|旧残差解释份额工作下端|
|---|---|---:|
|法向零频，p、Pp|g|0.1898501049%|
|同上|Pg|0，区间含零|
|同上|g+16Pg|0.0272181886%|
|同一位置，仅 p|g|0.1992128316%|
|同一位置，仅 Pp|Pg|0，区间含零|

第一行的发布整数端点可独立重算：

- 旧 Gram 下端 0.04862953726106809；
- 支付投影费后，保守有符号净幅度 2.71120852892×10^−6；
- 用发布成本上端给比例 0.0018985010494406687；
- 向下取整为 0.001898501049，即 **0.1898501049%**。

后者是“原旧残差平方被这个新方向解释的比例”。不是质量间隙、完整桥方差或整个目标的新增固定百分比。不同旧空间、不同几何的符号不作比较，多个试词下端不能相加。共同一步缓冲的 Pg 仍未检出。

还必须注意：主检验旧空间含 Pp，尚未证明该列只依赖中央窄带。因此不能把这行数据直接代入“旧、新都在同带”版本的 η 上界。对于传播列，稿件正确保留了

\[
\alpha=\inf_g
\frac{\|(1-\Pi_O)P^bg\|^2}{\|g\|^2}
\]

及它可能很小的风险。

### 统计强度

名义联合 95% 工作事件来自旧普通六步纯度风险 .015 和 48 个新单尾总风险 .035。它依赖平衡、外链独立性、整链 Student 模型及旧纯度输入。预置表只有本机指纹，没有第三方时间戳；原纯度梯存在未完整往返记录，本轮未重跑。冷热最大分离为约 1.631 个整链标准误，作为诊断有帮助，但不证明消除系统误差。

本次源作者只抽查重播 10 条链，不是重跑全部外链。本审阅没有重播任何生产链，只核发布整数端点。不得把两层核验范围合并描述为独立全链复算。

## 六、DUAL：可用来淘汰完整词库的有限读数

给定合法频率证书 b_k，可直接由同一分母的原平移反射矩下控距离，不拟合全部预测词。六格两点条件为 C>0.4D。

现有数据：

- n=1 的 C−0.4D 工作区间严格负；
- n=2 的区间跨零。

所以这两项都没有认证整类漏项；负号也不意味着已经完整覆盖。

三点证书确实可能强于所列两点比较。独立以有理数核验稿中的目标
F(u)=1/(u+1/4)−1/(u+3/5)：归一两点权随 u=1,2,3 增长，而三点差为 119/4680>0。它是抽象谱锥示例，不是一个已实现的 Wilson 目标。连续分离泛函还需逐有限格核合法系数，不能直接把连续最优权重贴到离散频率上。

## 七、下一项最有辨别力的任务

保留“增加能读到的新信息”的目标，但把验收放在固定正物理缓冲和同一旧残差上。取 n(a)a→s>0：

\[
m=P^{2n}p,\qquad o=P^np,\qquad g_n=P^ng .
\]

读同一组六量

\[
C_{pp}(2n),C_{pp}(3n),C_{pp}(4n),
C_{gg}(2n),C_{pg}(2n),C_{gp}(3n).
\]

令 d=C_pp(2n)>0，y=C_pp(3n)，x=C_pg(2n)，则

\[
S_m=C_{pp}(4n)-|y|^2/d,\qquad
S_g=C_{gg}(2n)-|x|^2/d,
\]

\[
A=C_{gp}(3n)-x^*y/d,\qquad
\eta=|A|^2/(S_mS_g)
\]

（两个残差成本为正时）。先对同一事件给有符号 A 和成本的严格区间，再比较格距与体积。有限热圆必须重付外弧与真空误差。若继续使用中央可读词，则让物理带宽保留正尺度，并用 SLAB 测其必要量级。

这六量把“目标更晚、旧词和新词都真实缓冲”放进同一可检查对象。新包尚未给这些量在无界晚阶、扩盒、细化后的共同正下界；也未替代从该裸源到原 Ward/全谱的匹配。

## 固定来源

- [README](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/38498f08378e394d6977fdf4e2b2ea2caef7c9c8/research/buffer-residual-2026-12-03/math_tools/handoffs/2026-12-03/buffer-residual/README.md)
- [UNBOUNDED](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/38498f08378e394d6977fdf4e2b2ea2caef7c9c8/research/buffer-residual-2026-12-03/math_tools/handoffs/2026-12-03/buffer-residual/UNBOUNDED.md)
- [SLAB](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/38498f08378e394d6977fdf4e2b2ea2caef7c9c8/research/buffer-residual-2026-12-03/math_tools/handoffs/2026-12-03/buffer-residual/SLAB.md)
- [CUTOFF](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/38498f08378e394d6977fdf4e2b2ea2caef7c9c8/research/buffer-residual-2026-12-03/math_tools/handoffs/2026-12-03/buffer-residual/CUTOFF.md)
- [DATA](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/38498f08378e394d6977fdf4e2b2ea2caef7c9c8/research/buffer-residual-2026-12-03/math_tools/handoffs/2026-12-03/buffer-residual/DATA.md)
- [DUAL](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/38498f08378e394d6977fdf4e2b2ea2caef7c9c8/research/buffer-residual-2026-12-03/math_tools/handoffs/2026-12-03/buffer-residual/DUAL.md)
- [AUDIT](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/38498f08378e394d6977fdf4e2b2ea2caef7c9c8/research/buffer-residual-2026-12-03/math_tools/handoffs/2026-12-03/buffer-residual/AUDIT.md)
- [PLAN](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/38498f08378e394d6977fdf4e2b2ea2caef7c9c8/research/buffer-residual-2026-12-03/math_tools/handoffs/2026-12-03/buffer-residual/PLAN.md)
- [measure.json](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/38498f08378e394d6977fdf4e2b2ea2caef7c9c8/research/buffer-residual-2026-12-03/math_tools/handoffs/2026-12-03/buffer-residual/measure.json)
- [包内 face-tower/README](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/38498f08378e394d6977fdf4e2b2ea2caef7c9c8/research/buffer-residual-2026-12-03/math_tools/handoffs/2026-12-03/face-tower/README.md)

独立算术结果：[review_checks.json](review_checks.json)。原文和来源清单按固定提交保存在审阅工作区；本公开包的来源路径及输入指纹见[inputs.json](../inputs.json)。

