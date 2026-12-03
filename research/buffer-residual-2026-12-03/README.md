# 一层可读信息的上限和同源两步残差

第十七轮工具侧回件。普通四维各向同性 SU(2) Wilson。**源和预测器的次数可以分开处理。** 在[联合面表](math_tools/handoffs/2026-12-03/buffer-residual/../face-tower/README.md)的假设下，源次数固定且保留固定正时间首段时，即使允许同一 y 间隙的预测器使用任意复杂的联合函数，先做反射偶化再作两格差，仍留有统一正比例的未解释平方。整体移到固定物理缓冲后，首段条件失效。另一条空间位移上界可以直接在那个尺度检验。

## 先选要比较的空间

|要回答的问题|可用结论|还需什么|
|---|---|---|
|预测器的多项式次数一直升高，能否完全读出一步传播波|[任意次数的一层漏项](math_tools/handoffs/2026-12-03/buffer-residual/UNBOUNDED.md) 对整个闭空间给共同下端|源 D 固定，首段时距严格为正，裸幂的相对结论保留相应空间限制|
|只读原位移，能否排除完整解释|[有符号频率检验](math_tools/handoffs/2026-12-03/buffer-residual/DUAL.md) 给非负谱锥和逐频配方，三点有时强于全部两点|同一分母的原反射矩，有限格须检验实际离散系数|
|允许对两层联合取非线性函数，目标已缓冲|[空间窄带](math_tools/handoffs/2026-12-03/buffer-residual/SLAB.md) 给全条件预测及新增残差份额的上端|目标反射奇且无该轴零频。物理宽度趋零时还要核归一动量紧性|
|新旧词本身都经过时间传播|[完整交叉与六项物理表](math_tools/handoffs/2026-12-03/buffer-residual/DATA.md) 给同一源的正交增益和失败记录|需同一物理时距的新数据，传播后的列未必在中央空间带内|
|表示裸幂所需的次数如何标定|[增长阶截断](math_tools/handoffs/2026-12-03/buffer-residual/CUTOFF.md) 给全时空余项 \(C_j e^{14\beta-N}\sum |a_i|^2,\ N\ge256\beta\)|用实际目标或实际旧残差作分母，仍须控制高次插值的成本|
|两条原边、双端反热、紧段插值的符号及条件|[独立复核](math_tools/handoffs/2026-12-03/buffer-residual/AUDIT.md) 和[有理试验](math_tools/handoffs/2026-12-03/buffer-residual/algebra.json)|解析证明没有完整形式化|

设 \(m=P^n p\)，p 为原面半差。在偶周期 L 下，取以奇反射面为中心、宽 w 格的中央 y 带，\(K=\lfloor L/w\rfloor\ge2\)。若 \(D=\|m\|^2>0,\ c=\operatorname{Re}\langle m,U_y m\rangle/D\)，则这个带上任意联合预测的总解释份额至多
\[
 \min\left(1,\frac L K\sqrt{1-\max(0,c)^2}\right).
\]
同一带内任何旧空间与扩充空间也服从该上端，分母可直接用**旧空间还未解释的平方**。若 \(na\) 固定、\(wa\to0\)，且实际目标的归一物理动量紧，则新增份额趋零。紧性条件尚未对该 Wilson 裸源证明。此时继续提高等时次数不如扩宽可读带或直接检验传播后的新列。

## 真实原读数

两旧盒原 28 和 56 尾的有符号端点全部重得。一步目标的整线与两格内下端分别为 1.3648447651%、1.3606006002%，两者共用后一事件。

[新批](math_tools/handoffs/2026-12-03/buffer-residual/DATA.md)取 \(6^3\times132,\ \beta=2.299188\)，32 条独立外链共 1792 帧。法向零频留 \(p,Pp\)，用等时 \(g=F_1/4\) 解释 \(P^2p\) 的旧残差，负向响应对应至少 **0.1898501049%** 的工作下端。单位置只留 p 时为 0.1992128316%，方向相反。新增 \(Pg\) 的两个检验均含零。三次试词的下端不可叠加。统计按[预置表](math_tools/handoffs/2026-12-03/buffer-residual/PLAN.md)另立名义 95% 工作事件，沿用本盒旧纯度，依赖平衡与整链模型。没有证明固定物理缓冲下的一致收缩或连续理论质量间隙。

## 复算

从压缩包根目录执行。需要 Python、NumPy、SciPy，额外选项用 Lean 和 C++17。输入见 [37 项散列](math_tools/handoffs/2026-12-03/buffer-residual/inputs.json)。五份报告均按原文件逐字节核验。新档的统计量以有理系数合成，另从空间位置重新组五列交叉。Lean 的 30 条命题只涉及标量。抽查模式重放八条上游和两条新链，全新链模式保留这八条上游并复算全部 32 条新链。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/buffer-residual/check.py --lean --fixture
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/buffer-residual/check.py --sample --jobs 3
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/buffer-residual/check.py --replay --jobs 3
~~~

[原两组](math_tools/handoffs/2026-12-03/buffer-residual/previous.json) · [新批端点](math_tools/handoffs/2026-12-03/buffer-residual/measure.json) · [第二种逐帧读法](math_tools/handoffs/2026-12-03/buffer-residual/position.json) · [有限正核、三频和打包对照](math_tools/handoffs/2026-12-03/buffer-residual/dual.json) · [标量核查](math_tools/handoffs/2026-12-03/buffer-residual/BufferResidual.lean)
