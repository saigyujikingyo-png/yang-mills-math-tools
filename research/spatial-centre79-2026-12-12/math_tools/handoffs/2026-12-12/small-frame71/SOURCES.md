# 固定来源、归一和独立复算

## 原始输入

本组计算取 [十月固定提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) 中的酉矩阵价、正边先验及每个正轴组合一次的作用。

* [YM/Gauge/MatrixGroup.lean 第 107–120 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L107-L120) 给归一的弦长及 \(2s(g)=|I-g|^2\)。[第 184–200 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L184-L200) 给概率 Haar。固定副本 SHA-256 为 6f711c96a30764ead7e4ceced4fd76a18c3ee307879945699b5059f3361a59d8。
* [YM/Wilson/Law.lean 第 22–87 行](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87) 记录正边概率乘积、总能量、原密度和配分。固定副本 SHA-256 为 8ed074914398a6fe8202cd4bf6ed72e1d8d5263375269c67dc7da1df91bd365c。

三个不同空间周期和时间周期沿用同一局部面价及边测度。本文取固定紧连通简单群的忠实酉表示，每个电边的标量 \(z_\beta\) 先除一次。还原未经电归一的 \(n\) 步迹须乘 \(z_\beta^{3Vn}\)。这里没有把电归一认作真空归一。本文的有限格估计独立推导，未经 Lean 形式化。

项目内可交叉核对第 55 轮 pressure55 的 README 第 2 节的原转移，第 62 轮 variance62 的 GAUGE (20)–(21) 的固定根图，以及本轮 small-flat71 的 TRANSFER (1002)、(1006) 的真实电归一与单边价格。这里的三维根图使用有效电阻和未归一的二范数，另保留常值方向。与本轮 spatial-well71 的 FAST (2) 衔接时，本文的 \(z\) 等于其 \(\tau z\)，从 \(dq\,dz\) 改用缩放后的 Lebesgue 测度须再乘常数密度的平方根。

## 复算方法

从项目根运行

    python3 -IB math_tools/handoffs/2026-12-12/small-frame71/check.py

脚本只用 Python 3 标准库，无网络、无外部数据、无文件写入。SHA-256 为 f74601e506f0508736ca2c36ba6c49c6b3e2f90b0b9b4c7ebf8fafbf7fd1c19c。使用显式异常，同一命令改为 -IOB 也核对所有判断。

1. 在 \(4^3\) 真三维环面用整数消元算标量根余子式，得 \(1657509127047778993870601546036901052416000000\)，乘 64 恰等于 63 个非零 Fourier 特征值之积。逐点以有理数检验根电阻向量 \(r_x\) 满足 \(\Delta r=2({\bf1}/V-\delta_o)\)，最大电阻为 \(13/30\)，故 (S3) 的 \(\mathcal R=1\)。
2. 基本 \(SU(2)\) 采用单位实四元数 \(e^u=(\cos |u|,\operatorname{sinc}(|u|)u)\)，\(\operatorname{sinc}(t)=\sin(t)/t\)，括号是两倍叉积。按四元数原乘法核对 (S14) 中 \(\mathscr E(t)=\mathscr E(-t)\)，再由旋转平均独立算出 \(J_u\) 和二次项。余差在参数减半时，最后三次误差比约为 \(15.9975313,15.9993828,15.9998457\)。在垂直于 \(u\) 的单位向量上，度量亏损除以 \(|u|^2\) 逼近 \(1/3\)，与 (S32) 的符号相符。
3. 四边闭环作独立的低维根体积测试，详见下一节。取 \(\beta=256,1024,4096,16384\)，\((k/h_\tau-1)/R_*^2\) 的读数为 \(0.75601564,0.92055718,1.11162530,1.31872067\)。同时核对四元数 Haar 常数、根 Gram、真指数微分和电归一。数值积分按 384、768 两种网格复算。
4. 在三种维数下逐点比较 (S22) 中的两份归一 Gaussian，再核 (S27) 的 Fourier 乘子上端。差核在位置空间非负，其 Fourier 变换确有负值。两种次序不可混用。用有理数核对 \(L\le\beta^{1/100}\) 时 \(a/\kappa\) 的上端指数为 \(-7/60\)，\(V\beta^{-1/24}\) 的上端指数为 \(-7/600\)。
5. 对 (S36)–(S41) 取交替双线性 \(B(y)\delta=y_1\delta_2-y_2\delta_1\)，\(f(y)=\exp(-|y-c|^2/(2a^2))\)，\(c\) 在前两个方向。用 \(f(y)h_s(y-y')f(y')\) 归一后，中点和差独立，协方差分别为 \((a^2/2)I,\ \rho I\)，其中 \(\rho=2a^2s^2/(2a^2+s^2)\)。矩阵核 Fourier 上端与实际二次型之差为 \((s^2-\rho)|c|^2\)，脚本用有理数核对。维数 387、\(a=s=1,c=0\) 时，换用 \(\|B(y)\|^2|\delta|^2\) 的粗界大了 \(1550/3\) 倍。

## 四边闭环的独立读数

为检查有限维体积常数，另用 \(n=4\) 条同向边组成的单个闭环。这个对照图是一维，三维结论的证明见正文。设常值边对数为 \(u\)，取正交横向坐标 \(\sqrt n\,u\in\mathbb R^3\)，第一点固定根。沿树逐点旋转后，根 Gram 等于普通路径的 Dirichlet Gram，标量行列式 \(n\)。因此 \(b_o(u)=n^{3/2}\)。正交补由旋转搬运的常值场张成，将 \(J_u\) 投上后得到
\[
     n^{-1}\sum_{i=0}^{n-1}\operatorname{Ad}(e^{i u})J_u=J_{nu}
\]
这里 \(i\) 是整数索引。故 \(J_o(u)=n^{3/2}\operatorname{sinc}(n|u|)^2\)。脚本直接组成 \(3n\) 阶根微分方阵与 \(3(n-1)\) 阶 Gram，独立数值求行列式对照。

电核一端取 \(u=(R_*/(2\sqrt n),0,0)\)，另一端取 \(u'=u+(0,\tau\sqrt{\log\beta}/\sqrt n,0)\)。顶点规变沿环依次积分，因单步密度是类函数，结果正是 \(n\) 次群卷积在 \(e^{nu}e^{-nu'}\) 的值。具体地，令 \(p_i\) 与 \(p'_i\) 为沿前 \(i\) 条边的两份原积，把根规变换为 \(p_i g_i (p'_i)^{-1}\)。所有内部 Haar 不变，初值为单位元，终值为两圈商，单步弦价化成相邻变量之差。酉核还须乘 \(j_G\sqrt{J_o(u)J_o(u')}\)，此处 \(j_G=1/(2\pi^2)\)。

用四元数极角 \(x\in[0,\pi]\)，径向 Haar 为 \((2/\pi)\sin^2 x\,dx\)，角度条件下方向均匀。令
\[
 f_\beta(x)=e^{-2\beta\sin^2(x/2)},\qquad
 c_j=\frac2\pi\int_0^\pi f_\beta(x)\sin x\sin(jx)\,dx,\quad
 \chi_j(x)=\frac{\sin(jx)}{\sin x}.
\]
则 \(c_1=z_\beta\)，\(f_\beta=\sum_{j\ge1}c_j\chi_j\) 由正弦展开。两个固定角 \(x,t\) 的独立方向乘积的极角 \(v\) 满足 \(\cos v=\cos x\cos t+\sin x\sin t\,U\)，\(U\) 在 \([-1,1]\) 均匀。换元积分得 \(E\chi_j(v)=\chi_j(x)\chi_j(t)/j\)。故归一 \(n\) 步密度在角 \(\theta\) 上等于
\[
                 \sum_{j\ge1}j\,\left(\frac{c_j}{j c_1}\right)^n
                                   \chi_j(\theta).
\]
数值复算用 \(x\le12/\sqrt\beta,\ j\le9\sqrt\beta\) 的有限截断。还由同一个径向积分的 Taylor 系数检查
\(z_\beta/[j_G(2\pi/\beta)^{3/2}]=1-3/(8\beta)+O(\beta^{-2})\)，一次系数来自三维标准 Gaussian 的 \(E(|X|^4/24-|X|^2/3)=15/24-1\)。这些浮点读数供量纲和符号检验，不作为限序交换或三维上界的证明。
