# 普通周期粗化能保留哪些接缝与谱信息

十月工程的精确粗化保存每个原等边周期盒的**未归一配分**。即使在同一空间的所有时间长度上都保存这些配分，再加上完全相同的普通粗场多点律、空间平移和立方对称，也不足以决定平移接缝。下面给出一对严格正转移作为反例。对真实有限 Wilson 格，另一条可证路径是在一个时间段的两端保留粗空间链接，用**混合扇区核的条件方差**控制被积分掉的量。这个上界可直接接到原热圆，只需要一次普通开段的参考振幅。

## 十月公开接口保存的量

固定十月提交 `3456e5e…`。`StepData.density` 先对各点的标架和各边的选择求和，再给提议的粗链接乘上以 Haar 为参考的噪声密度。`IsKernel.total` 在每个细四维场上成立。`push_integral` 对任意可积输入保持总积分。`History.Transfer` 将实际粗密度等同于细层有效密度的推前，`History.partition_eq` 将所有有效层的未归一积分等同于该原裸盒配分。`BlockControl.symmetric` 同时平移两份**整个**构型，细层平移量是粗层平移量的嵌入。[块核和密度](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Block.lean#L21-L79) · [推前保持积分](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Push.lean#L33-L43) · [共同平移](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L120-L128) · [实际周期配分](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L223-L249)

`Site n` 的四个坐标共用 `ZMod n`，层指标和体积指标给出同一个边长 `side m p`。因此将空间固定、只使时间加倍的纯度 \(p(n)=Z(2n)/Z(n)^2\) 需要一项额外几何输入。如果对同一空间的两个时间长度另有**绝对**推前和可控的粗积分，则其比值直接给 \(p(n)\)。若粗密度各带一个未知常数 \(c_n\)，纯度还乘 \(c_{2n}/c_n^2\)。相同逐时间步常数 \(c_n=c^n\) 会完全抵消。原接口的 `push_slice` 在此指固定一整个粗四维构型 \(V\) 的积分切片。它也没有指定某个粗空间片上的 Gauss 转移。[边长及原格距](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L26-L103) · [四维周期类型](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Site.lean#L16-L33) · [积分切片](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Push.lean#L16-L24)

可以在普通热圆上精确写入两个新量。设 \(t(x,y)>0\) 为已作 Gauss 投影的一步核，在一个切口把末片记为 \(x\)、首片记为 \(y\)。给定空间平移 \(g\)，普通热圆期望 \(t(x,gy)/t(x,y)\) 给出 \(Z(g,n)/Z(n)\)，其中 \(Z(g,n)=\operatorname{Tr}(U_gT^n)\)，平移方向按 \(U_g f(x)=f(g^{-1}x)\) 约定。在两份独立的同长普通圆上，有
\[
 p(n)=\mathbb E\,
 \frac{t(x_1,y_2)t(x_2,y_1)}{t(x_1,y_1)t(x_2,y_2)} .                         \tag{1}
\]
分子把两条开路接成一条双长圆。任一个插入 \(L\) 都可随原密度推前，精确的粗插入为 \(\mathbb E[L\mid V]\)，对 (1) 则条件在两份粗场上。若已证粗比较量 \(L_c>0\) 与这个条件期望逐点相差至多对数 \(\epsilon\)，相应正配分比的对数也只差 \(\epsilon\)。这项误差只作用在一次接合。全空间平移等变只把切口和两端一同搬走，不能估出 \(\mathbb E[L\mid V]\)。而多个正接缝作 Fourier 相减时，即便每项有固定的相对精度，也仍可能淹没指数小的扇区热权。[有平移边界的热迹](https://arxiv.org/abs/1011.2727) · [格点规范场的扇区投影和分层积分](https://arxiv.org/abs/1012.2562)

## 相同普通绝对配分和相同平移表示的反例

取 \(\Gamma=(\mathbb Z_2)^3\)。可见空间为 \(Y=\Gamma\)，隐藏空间为 \(D=\Gamma\times\mathbb Z_2\)，配计数内积，两个模型中的空间平移同为 \(g:(y,j,c)\mapsto(y+g,j+g,c)\)。记 \(P\) 为相应空间到常数的正交投影，\(P_\phi\) 为到符号函数 \(\phi\) 的一维正交投影。可见转移 \(C=vI+(1-v)P\)，两个隐藏转移为
\[
 S_\phi=sI+(1-s)P+(r-s)P_\phi,\qquad
 \phi_0(j,c)=(-1)^c,\qquad \phi_1(j,c)=(-1)^{j_1+j_2+j_3}.
\]
取 \(0<s<v<r<1\)。每个 \(S_\phi\) 正定、保持常数，最小矩阵元至少 \((1-r)/16\)。两个细转移 \(T_i=C\otimes S_{\phi_i}\) 都有唯一真空，保持同一立方对称。粗空间片按同一个严格正通道读取 \(y\)，以概率 \(7/8\) 原样记录，其余均匀重抽。该通道同时适用于任意时间抽稀。

任意普通闭路径上的任何粗场观测，其**未归一**积分均分解为可见路径积分乘 \(1+r^n+14s^n\)，两模型逐个时间长度一致。甚至把整个可见场逐时精确保留，也恢复不了隐藏的空间字符。对非零轴平移 \(g=e_1\)，隐藏的平移热迹为
\[
 1+\chi_\phi(g) r^n-[1+\chi_\phi(g)]s^n,\qquad
 \chi_{\phi_0}(g)=1,\quad\chi_{\phi_1}(g)=-1 .
\]
原因是隐藏平移本身的迹为零。设 \(M\) 为头两个平移皆奇的扇区。第一模型在 \(M\) 上的谱半径恰为 \(v\)，第二模型为 \(r\)。取 \(v=1/4,s=1/16,r=63/64,n=8\) 得

| 隐藏慢模 | 普通热纯度 | 一轴平移配分比 | 双轴混合谱底 \(aE_M\) |
|---|---:|---:|---:|
| 平凡字符 | 0.5018716310 | 0.9998779407 | 1.3862943611 |
| 三轴皆奇 | 0.5018716310 | 0.0629025582 | 0.0157483570 |

只凭普通**归一**推前甚至不能限制纯度。增加一个完全未观测的 \(D'\) 态刷新转移 \(rI+(1-r)P\)，普通粗律在所有时长保持不变，纯度乘
\[
  \frac{1+(D'-1)r^{2n}}{[1+(D'-1)r^n]^2}.
\]
固定 \(n\)，先取较大的 \(D'\)，再让 \(r\) 充分接近 1，所得因子可任意小。在单个指定的 \(n\) 上，还能调一个共同逐步标量使普通绝对配分恰好也保持不变。该反例检验从普通推前和对称性推理的逻辑范围。实际 Wilson 转移还有局域结构可供利用。

## 一个半圆、两个粗端点的正谱界

在同一有限物理空间上，原 Wilson 转移 \(T\) 为正自伴算子，可把 Gauss 投影保留在两端，取全空间片的乘积概率 Haar 为 \(\mu\)。令 \(G\) 为原指定物理平移生成的有限群，\(M\) 为两个方向均非平凡的正交投影，\(Q\) 是保持真空的平移扇区投影，可取 \(Q=I\)。取 \(k\ge1\)，写 \(K=T^k,\ K_A=K A\)，\(\lambda_0=\|T\|_{\rm op}\)，\(\lambda_M=\|TM\|_{\rm op}\)。假定 \(K\) 为 Hilbert–Schmidt。有限正耦合 Wilson 格的 Gauss 核为有界连续核。[原 Wilson 转移](https://bib-pubdb1.desy.de/record/396349?ln=en)

给每个端点 \(x\) 任取空间片上的 \(G\)-等变读数通道 \(\kappa_x(dy)\)，粗参考测度定为 \(\nu=\mu\kappa\)。在独立的两份 \(\mu(dx)\kappa_x(dy)\) 下定义
\[
 B_A(y,y')=\mathbb E[K_A(x,x')\mid y,y'],\qquad
 D_A=\mathbb E\,\operatorname{Var}(K_A(x,x')\mid y,y').
                                                                            \tag{2}
\]
复核用 \(\operatorname{Var} f=\mathbb E|f-\mathbb E f|^2\)。这是端点 Haar 先验，段内动力学已全部放进 \(K_A\)。以 \(L^2(\nu)\) 为粗片空间。取其任一单位向量 \(v_*\)，使 \(b_Q=\langle v_*,B_Qv_*\rangle>0\)。于是
\[
 \boxed{\quad
 \frac{Z_M(2k)}{\lambda_0^{2k}}\ \le\
 \Theta=\frac{\|B_M\|_{\rm HS}^2+D_M}{b_Q^2},\qquad
 \frac{Z_M(N)}{Z(N)}\le\Theta^{N/(2k)}\quad(N\ge2k).
 \quad}                                                                    \tag{3}
\]
第一式的分子等于 \(\|K_M\|_{\rm HS}^2\)，由全方差公式得到。令 \(L v(x)=\mathbb E[v(y)\mid x]\)，它是与平移交织的压缩映射，\(B_Q=L^*K_Q L\)，故 \(b_Q\le\lambda_0^k\)。第二式对 \(M\) 内各非负本征值取幂，使用 \(Z(N)\ge\lambda_0^N\)。可以用正的粗片常数函数作 \(v_*\)，此时 \(b_Q\) 为原开段在两个自由时间边界上的积分。校准核的共同标量在 (3) 中相消。

式 (3) 的残差对整个 \(k\) 步段只记一次。取 \(2ka\to t_P>0\)，\(2k\le P/a\)，固定 \(P\) 先沿原 \(a\to0\)，再沿原选定体积扩大。若 \(-\log\Theta/(2ka)\) 的该双重下极限为 \(m>0\)，等边原圆的混合动量热权有物理指数至少 \(m\)，已有热端矩和相支撑判据遂给每个所选支撑相的质量下界 \(m\)。把某个固定短段的 \(\Theta\) 用于更长热圆时，\(N/(2k)\) 确实乘在对数代价上。段内接缝和粗化微步的个数不另入指数。这里仍缺沿实际细化的 \(D_M/b_Q^2\)、\(\|B_M\|_{\rm HS}/b_Q\) 的统一估计。[热端到各相](thermal_momentum_transport.md#一个只需时间谱的直接证明) · [短圆纯度判据](mixed_paired_short_circles.md)

若已有粗片的热纯度估计，可改用两个扇区，取得
\[
 \frac{Z_M(2k)Z_Q(2k)}{Z_Q(4k)}
 \ \le\
 \frac{(\|B_M\|_{\rm HS}^2+D_M)(\|B_Q\|_{\rm HS}^2+D_Q)}
      {\|B_Q^2\|_{\rm HS}^2}.                                                \tag{4}
\]
因为 \(\|B_Q\|_4\le\|K_Q\|_4\)，双圆分母沿有利方向比较。若只需有限空间的谱边，可以省去粗混合态的重数，得到
\[
       (\lambda_M/\lambda_0)^{2k}\le
        \frac{\|B_M\|_{\rm op}^2+D_M}{b_Q^2}.                                \tag{5}
\]
在联合空间 \(L^2(\mu(dx)\kappa_x(dy))\) 等距嵌入细空间的函数 \(f(x)\) 和粗空间的函数 \(v(y)\)。将原核延拓为在联合空间上只读 \(x,x'\) 的核 \(\widehat K_M\)，记 \(P\) 为粗函数的正交投影。则 \(\|\widehat K_M-P\widehat K_M P\|_{\rm HS}^2=D_M\)。对任一单位向量 \(w\) 置 \(p=\|Pw\|^2\)，秩一投影 \(|w\rangle\langle w|\) 正交于粗算子部分的 Hilbert–Schmidt 范数为 \(\sqrt{1-p^2}\)。故 \(\langle w,\widehat K_Mw\rangle\le p\|B_M\|_{\rm op}+\sqrt{1-p^2}\sqrt{D_M}\)，再用二维 Cauchy–Schwarz。(3) 同时计入态数，(5) 单独给出的谱边仍允许很大的热重数。

另一种可检验的支撑条件是，低能区 \(0<E<E_*\) 内每个归一混合能量本征向量 \(\psi\) 都满足 \(\|L^*\psi\|^2\ge c>0\)。于是 \(\|B_M\|_{\rm op}\ge c\,\lambda_\psi^k\)，因为 \(K_M\ge\lambda_\psi^k|\psi\rangle\langle\psi|\)。如果已证 \(\|B_M\|_{\rm op}/b_Q<c e^{-kaE_*}\)，这个能窗为空。只要求低能支撑且代价 \(c^{-1}\) 对整段只出现一次。上面的隐藏三奇字符恰好使相应可见度为零。

对总热迹也有整圆只付一次的版本。记 \(B_M(N)=L^*T^NML\)，\(\mathcal H_E=M\ker(T-\lambda_0e^{-aE}I)\)。在 \(0<E<E_*\) 内甚至只需每个非零 \(\mathcal H_E\) 的**平均**可见度 \(\operatorname{Tr}_{\mathcal H_E}(LL^*)/\dim\mathcal H_E\ge c\)。在有限盒中唯一真空在 \(M\) 外。对任意 \(N\ge n_0\ge1\)，按能量分开求和就得到
\[
 \frac{Z_M(N)}{\lambda_0^N}\le
 c^{-1}\frac{\operatorname{Tr} B_M(N)}{\lambda_0^N}
 + e^{-a(N-n_0)E_*}\frac{Z_M(n_0)}{\lambda_0^{n_0}}.                       \tag{5a}
\]
这里高能项可换成 \(n_0\) 时的高能热迹。若有一个原开段与粗核的比较给出 \(\operatorname{Tr}B_M(N)/\lambda_0^N\le A_{\rm vis}e^{-aNm}\)，则 \(c^{-1}A_{\rm vis}\) 在任意长圆都只乘一次。在 \(aN=P\) 上，只要两个前因子的正对数 \(\log^+(A_{\rm vis}/c)\) 和 \(an_0E_*+\log^+(Z_M(n_0)/\lambda_0^{n_0})\) 在原双限中均为 \(o(P)\)，就有热权指数至少 \(\min(m,E_*)\)。若粗核比较是从每一微步的乘法误差迭代得到，应将那些误差按实际步数纳入 \(A_{\rm vis}\)。

## 对真实 \(SU(2)\) 空间直边读数的方差上端

选择粗空间格的直边路径，路径间可共顶点，细边集互斥。读数是每条路径的有序链接乘积。它对共同粗空间平移等变，可在任何径长上定义，另行作用在原空间片的两端。原 Gauss 核在两个端点各自规范不变，粗路径乘积的端点规范变换仍由相应粗顶点作用。一条路径长 \(b\)，写 \(u_1,\ldots,u_b\) 及 \(p_i=u_1\cdots u_{i-1}\)。对单位圆 \(SU(2)=S^3\) 的正交虚四元数基 \(X_\alpha\)，令
\[
 {\cal D}_i^\alpha f
  =\left.\frac{d}{d\theta}\right|_0
    f(\ldots,p_i^{-1}e^{\theta X_\alpha}p_i u_i,\ldots).
\]
该导数在乘积上施加同一左乘。对任一光滑端点函数 \(f(x,x')\)，在一个端点定义
\[
 {\cal E}_{\rm fib}^{x}(f)=
 \sum_{\text{离开全部路径的边 }e}|\nabla_ef|^2
 +\sum_{\text{路径 }\gamma}\frac{2}{|\gamma|}
      \sum_{i<j\in\gamma}\sum_{\alpha=1}^3
       |({\cal D}_i^\alpha-{\cal D}_j^\alpha)f|^2 .
\]
在两个端点各加一份，有确定性估计
\[
 D_M\le \frac13\int[{\cal E}_{\rm fib}^{x}(K_M)+
                      {\cal E}_{\rm fib}^{x'}(K_M)]\,d\mu(x)d\mu(x').        \tag{6}
\]
固定每条路径乘积后从任意锚边 \(j\) 解出其链接，其余边的条件分布为独立概率 Haar。固定乘积改变边 \(i\ne j\) 时，锚边作唯一补偿，沿所选正交基的切向导数为 \({\cal D}_i^\alpha-{\cal D}_j^\alpha\)。单位三维球上首个正 Laplace 本征值为 3，乘积概率的 Poincaré 常数保持 \(1/3\)。对两端所有自由坐标应用该不等式，再对每条路径的锚均匀平均，每个无序对 \((i,j)\) 恰出现两次，得系数 \(2/|\gamma|\)。等价地，一条路径的贡献为两倍的各边导数相对其路径平均的平方偏差和，只依赖乘积的函数在该路径上贡献为零。此处估计省去随块长额外增长的 Poincaré 常数，仍需控制实际梯度之和相对于原开段振幅的大小。[球面谱的推导](https://canzani.web.unc.edu/wp-content/uploads/sites/12623/2016/08/Laplacian.pdf)

确定性复算命令为 `OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.mixed_paired_block_map`。程序对同谱反例核验普通绝对粗场三点权、八步接缝、热纯度和扇区谱边。在另一组与粗投影不对易的矩阵上，由显式后验概率独立复算 (2)。取 \(b_Q=\|B_Q\|_{\rm op}\)，(3) 给 \(\Theta=6.68028\times10^{-6}\)（向上舍入），程序也逐一核验 \(N=2k,2k+1,4k\) 的热权上界。(4) 的直接值约 \(6.66683\times10^{-6}\)，上界 \(6.69406\times10^{-6}\)。(5) 的直接值约 \(3.16233\times10^{-6}\)，上界 \(6.65932\times10^{-6}\)。长度 5 的 \(SU(2)\) 非交换乘积在所有锚、非锚边和三个方向上还核验了 (6) 的切向恒等式，中心差分的最大误差为 \(8.9\times10^{-11}\)。[独立矩阵与四元数校验](mixed_paired_block_map.py)
