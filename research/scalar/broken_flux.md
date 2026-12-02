# 四组 Wilson 磁面全部开启后的局域通量、谱泄漏与伴随方环

在偶边长 \(L\ge4\) 的三维周期格令全部四组空间磁面参与 \(SU(2)\) Hamiltonian。每条动态链接的电能为 \(-\Delta_e/(2\tau)\)，每个磁面带 \(-\gamma_p P_p\)，\(P_p=\operatorname{Tr}U_p/2\)。允许不均匀耦合，均匀取值也包括在内。\(E_0,\Omega>0\) 指这个**全层算子**的有限盒地能和归一化真实真空。以下结果控制原中心通量的混合量，并给出完全逃过这些翻转的局部场在真空中的定量谱权。[双层的中心翻转与核比较](flux_semigroup.md) · [连续时间格点 Hamiltonian](https://doi.org/10.1103/PhysRevD.11.395)

## 移去八张面即可比较一条局域通量

保留此前的四棱中心翻转 \(T\)。全立方格中，四条棱的四张内侧面各含两条翻转棱，八张外侧面各含一条；恰有这十二张磁面触及它。定义
\[
 H^\circ=(H+THT)/2,\quad W=H-H^\circ,\quad
 b=\sum_{p\in{\rm 八张外侧面}}|\gamma_p|.
\]
所以 \(H^\circ\) 仅移去这八处势，\(TWT=-W,\ \|W\|\le b\)。远处四组磁面全数保留。\(H^\circ\) 的正地态为偶，因而 \(E_0\le E_0^\circ\)。对 \(H^\circ\)，上一节的单带核证明仍逐行成立，因为触及该带的就剩四个内侧磁面。记 \(m>0\) 为它的奇扇区相对 \(E_0^\circ\) 的任一已证下界。若四个内侧耦合绝对值至多为 \(\Gamma\)，可取此前的局域热核界；在 \(3/(2\tau)>4\Gamma\) 时还可取 \(m=3/(2\tau)-4\Gamma\)。这些常数都与远处作用和体积无关。[二十四种模板的局域几何检验](broken_flux.py)

令 \(P_\pm=(1\pm T)/2,\ A=H-E_0,\ D=P_-A|_{\mathrm{ran}P_-}\)。此对角块是 \(H^\circ-E_0\) 的奇限制，故 \(D\ge m\)。设 \(L_u=\mathbf1_{[0,u]}(A)\)，\(0\le u<m\)。在 \(\operatorname{ran}L_u\) 到奇子空间之间，\(X=P_-|_{\operatorname{ran}L_u}\) 满足
\[
 DX-X A|_{\operatorname{ran}L_u}=-P_-W P_+|_{\operatorname{ran}L_u}.
\]
把右边夹在 \(e^{-tD}\) 与 \(e^{tA|_{\operatorname{ran}L_u}}\) 之间，对 \(t\in[0,\infty)\) 积分即给 \(X\)。故
\[
 \|P_- L_u\|\le \frac b{m-u},\qquad \|P_-\Omega\|\le b/m .
\]
对任一被 \(T\) 翻为奇号的有界观测量 \(O\)，它把奇偶空间交换。在真实真空中有
\[
 \|\mathbf1_{(0,u]}(A)O\Omega\|^2
 \ \le\ \|O\|^2\left(\frac b{m-u}+\frac b m\right)^2 . \tag{1}
\]
用正能投影已扣除真空分量。若 \(O\) 厄米，真实连通时间关联的上界是式 (1) 加 \(e^{-ut}\operatorname{Var}_\Omega(O)\)。这里跨过低能窗后才用指数因子。例取均匀全层 \(\tau\gamma_p=1/100\)，则 \(\tau m=73/50,\ \tau b=2/25\)。对原奇的基本 \(P_p\)，在 \(u=m/2\) 的正能谱权至多为 \(144/5329\)。[Sylvester 方程和谱子空间的积分论证](https://repository.ias.ac.in/2521/1/2521.pdf)

这个泄漏有一个明确的偶通道表达式。对相对地能 \(0<E<m\) 的本征态 \(\phi\)，写 \(\phi_\pm=P_\pm\phi,\ R_E=(D-E)^{-1}\)，类似定义 \(\Omega_+\)。从奇分量方程得到 \(\phi_-=-R_E W_{-+}\phi_+\) 和 \(\Omega_-=-R_0W_{-+}\Omega_+\)。因此
\[
 \langle\phi,O\Omega\rangle=
 -\langle\phi_+,[O_{+-}R_0W_{-+}+W_{+-}R_E O_{-+}]\Omega_+\rangle .
\]
下标是相应的投影块。这是含完整奇区 resolvent 的恒等式。对一张重新打开的面 \(O=P_p\)，恢复势中就含同一个 \(P_p\)；裸乘积 \(P_p^2=(1+\chi_3(U_p))/4\) 已具有伴随表示分量。上式给出了须在哪个偶空间进一步估计的具体算子。

## 空间正密度的奇荷及其误差

固定一个四棱模板，各坐标以 4 为步长平移，保留 \(N=\lfloor L/4\rfloor^3\) 个立方体。余下的周期空隙至少为 4。各块的十二张接触磁面互不重合，任何单位方格至多接触一个被选块。对全 \((\mathbb Z_2)^N\) 平均得 \(H^\circ\)，此时 \(H=H^\circ+\sum_i W_i\)。每项仅在其自己的标签上为奇，\(\|W_i\|\le b_i\)。取各块共同的 \(m\)，双层的条件 Brownian 桥论证在这里给
\[
 H^\circ-E_0^\circ\ \ge\ m\sum_i P_i^-.
\]
对任一归一化态，\(|\langle W_i\rangle|\le2b_i\|P_i^-\psi\|\|P_i^+\psi\|\)。取 \(0<\delta<1\)，得到全层真实能量的算子型不等式
\[
 H-E_0\ge(1-\delta)m\sum_i P_i^-
                  -\sum_i\frac{b_i^2}{\delta m}P_i^+ .
\]
若 \(b_i\le b\)，任何真实平均激发能至多 \(u\) 的单位态都满足
\[
 \frac1N\sum_i\|P_i^-\psi\|^2
       \le\frac{2u}{Nm}+4(b/m)^2 .
\]
逐项取两维二次型的最小值还给地能改变量
\[
 0\le E_0^\circ-E_0\le
 \sum_i\frac{\sqrt{m^2+4b_i^2}-m}{2}\le\sum_i b_i^2/m .
\]
这些估计计量原通量投影 \(P_i^-\) 在真实波函数中的密度。数值上 \(b/m\) 较大时，单块谱权界可退至平凡上界 1。

## 全层真实真空加权的条件方差

令 \(\rho=\Omega^2,\ \int\rho=1\)。对 \(f\Omega\) 的幅函数 \(f\)，沿 \(T\) 的二点轨道、用真实条件概率取方差，再对轨道平均，恰为
\[
 \mathcal V_T(f)=\frac12\int
  \frac{\rho(U)\rho(TU)}{\rho(U)+\rho(TU)}
          |f(U)-f(TU)|^2\,dU .
\]
在破缺后 \(\mathcal V_T(1)=0\) 仍精确成立，因而它适合用真实地态作 Dirichlet 比较。对四条链接组成的块 \(B\)，设 \(b_{\rm all}\) 为全部十二张接触面的耦合绝对值之和，\(a_s=\min k_s/\max k_s,\ s=t/(2\tau)\)，其中 \(k_s\) 是归一化 Haar 下的单链接热核。对只在 \(B\) 上不同的两个起点和任一相同终点，条件于外部 Brownian 路径后比较核，得全核的双向比都至少为 \(e^{-2tb_{\rm all}}a_s^4\)。将核作用在 \(\Omega\) 并用 \(e^{-tH}\Omega=e^{-tE_0}\Omega\)，得 \(\sup_{U_B}\Omega/\inf_{U_B}\Omega\le R=e^{2tb_{\rm all}}a_s^{-4}\)，外部构型任意。

给定外部链接，块内条件概率密度的最大与最小比至多 \(R^2\)。用 product Haar 的 Poincaré 不等式（第一非零 Casimir 为 3），先以 Haar 平均为试探常数、再比较密度，得块条件方差至多为 \(R^2/3\) 乘该块条件梯度能。给定 \(T\) 轨道比仅给定块外链接包含更多信息，故其平均条件方差至多为块条件方差。对一组任意边不交的 \(B_i\)，可以加总
\[
 \sum_i\mathcal V_{T_i}(f)
     \le\frac{2\tau}{3}\max_i R_i^2\,
             \langle f\Omega,(H-E_0)f\Omega\rangle . \tag{2}
\]
此处每 2 格重复同一模板就能取 \(V/8\) 个块；块之间允许有恢复后的磁面耦合。求和时只用链接梯度不重复。式 (2) 对任意恢复耦合强度成立，常数依赖十二处耦合与所选时间步。[紧群上的有界势 Feynman–Kac 核](https://arxiv.org/abs/1108.5082)

## 一个中心翻转完全漏掉、却保有有限能谱权的局部场

对任意基本方环，取伴随 Wilson 环 \(B_p=\chi_3(U_p)=4P_p^2-1\)。每个链接乘以任意中心元都让 \(B_p\) 原值保持，故对全部模板 \(\mathcal V_T(B_p)=0\)。可以不用真空的未知精确密度，给出全体积一致的非零方差下界。

任选其一条边 \(e\)，记 \(B_e=\sum_{p\ni e}|\gamma_p|\)。删去该边的四个磁面，余部变成单边动能和外部算子的和。一方面单边 Haar 乘外部真空的试探给 \(E_0\le E_{0,\rm ext}\)，另一方面真实基态期望给 \(E_0\ge E_{0,\rm ext}+K_e/(2\tau)-B_e\)，其中 \(K_e=\int|\nabla_e\Omega|^2\)。故 \(K_e\le2\tau B_e\)。

给定其余链接，Haar 下的 \(P_p=x\) 有密度 \(2\sqrt{1-x^2}/\pi\)。对任一实数 \(a\)，区间条件 \(|4x^2-1-a|\le\epsilon\) 的 Haar 概率至多为 \((2\sqrt2/\pi)\sqrt\epsilon\le\sqrt\epsilon\)，因为两段 \(x\) 区间的总长度至多 \(\sqrt{2\epsilon}\)。单位 \(S^3\) 用归一化体积有 \(\|v\|_6^2\le\|v\|_2^2+\tfrac43\|\nabla v\|_2^2\)。在单边上对 \(\Omega\) 使用该不等式及 Hölder，再对其余链接积分，得
\[
 \Pr_\Omega(|B_p-a|\le\epsilon)
       \le \epsilon^{1/3}(1+4K_e/3).
\]
取 \(a=\langle B_p\rangle_\Omega,\ \epsilon=[2(1+4K_e/3)]^{-3}\)，有
\[
 \operatorname{Var}_\Omega B_p\ge
 d_{\rm adj}=\frac1{128(1+8\tau B_e/3)^6}>0.
\]
又因 \(|\nabla_e B_p|^2=64P_p^2(1-P_p^2)\le16\)，其中心化场态的真实谱首矩至多为 \(32/\tau\)。所以至少 \(d_{\rm adj}/2\) 的中心化谱权位于 \(0<E\le64/(\tau d_{\rm adj})\)（有限盒的真空唯一）。这使盲区在热力学极限也具有统一非零的等时方差与有界能量矩。极限时这些谱权可能趋近零能量，此论证不规定其正能阈值。[Beckner 在球面上的尖锐 Sobolev 不等式](https://annals.math.princeton.edu/1993/138-1/p05)

## 二阶谱泄漏为何仍可延伸至任意低能

一项恰可复算的三态比较检验式 (1)。取两个偶态 \(g,a\) 和一个奇态 \(o\)，\(g\) 的地能固定为零。在 \((a,o)\) 上令
\[
 H^\circ=\operatorname{diag}\{\ell+b^2/(M-\ell),M\},\qquad
 W_{ao}=W_{oa}=b,\quad 0<\ell<M .
\]
其余 \(W\) 元素为零。比较算子奇隙为 \(M\)，实际 \(H\) 的最低正特征值恰为 \(\ell\)，对应未归一化向量 \((M-\ell,-b)\)。令 \(O=|g\rangle\langle o|+|o\rangle\langle g|\)，则真实 \(Og\) 落入此低能级的谱权为 \(b^2/[(M-\ell)^2+b^2]\)。给定 \(b,M\) 可以取任意小的正 \(\ell\)，且当 \(b/M\) 小时确有二阶谱权。这个三态例只检验块谱比较所使用的抽象假设。

下一步需要控制多链接真空条件概率之间的相关，或直接估计 Schur 公式中的偶区算子。固定格距上的式 (1)、(2) 和伴随场证书尚未给出工作组所构造物理迹的连续质量阈值。[工作组固定提交中的物理场规格](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean)

~~~bash
python3 -B -m scalar.broken_flux
~~~
