# 所有提升通量及离散相位的局域反射表

本页包括不连通的十月指定矩阵群。用 [CUT](CUT.md) 的 \(G,H,F,f,A,k\)，取有限 \(\Gamma\le Z(G)\cap H\)，\(g=|\Gamma|\)，\(C=\pi^{-1}\Gamma\)，\(c=kg\)。\(G\) 的共轭须能提升到所选的 \(\widetilde H\)，可用单连通紧覆盖。有限商一般会非平凡作用于 \(A\)。记
\[
           N_F=|\operatorname{Hom}(\mathbb Z^4,F)|.
\]
全篇按**原普通** \(Z\) 归一，取指定原方体及原限序。与 [PHASE](PHASE.md) 的三条空间绕圈不同，本页在计标架时要求**四条**有限商绕圈全平凡。带标架和无标架的两个真核可以同时使用。

## 1　记号和主结果

用[第 86 轮 COMBINED](../physical-confinement86/COMBINED.md) 的全圆事件和标架。取 \(w\in C^6\)，其空间、时间周期记为 \(m,e\)。给定局域读数 \(Y\)，定义
\[
 \begin{split}
 W_w(Y)&=\mu_{\pi w}\!\left(
       \mathbf1_{\mathcal E}\mathbf1_{\mathrm{tr}}
       \#\{\kappa:w_\kappa=w\}\,Y\right),\\
 \Phi_{m,\chi}(Y)&=g^{-3}\sum_{e\in C^3}
                              \overline{\chi(e)}\,W_{m,e}(Y),
                     \qquad\chi\in\widehat{C^3}.
 \end{split}                                                       \tag{T62}
\]
\(\mathrm{tr}\) 为有限商四绕圈全平凡。当 \(F=1\)，每个合格场只有一份标架。用 \(i\) 作时间时可再加上标 \(i\)。\(W\) 是正测度，\(\Phi\) 在有限格只按复测度使用。归一因子 \(g^{-3}\) 来自每一步 \(\Gamma^3\) 电缝均匀平均。若换另一时间方向，交替二形式的取向及傅里叶角色同步变化。

**结论。** 可就同一原提取再取共同子列，使每项 \(W_w,\Phi_{m,\chi}\) 对真分离词的极限分别为
\[
                \int_X u_w S_\xi\,d\gamma,\qquad
                \int_X r_{m,\chi} S_\xi\,d\gamma.
\]
同时对所有轴及 \(\gamma\) 几乎每个相有
\[
 \boxed{\begin{gathered}
       u_w\ge0,\qquad u_{sw}=u_w,\qquad
       r_{m,\chi}=g^{-3}\sum_e\overline{\chi(e)}u_{m,e}\ge0,\\
       r_{m,\chi}\le r_{m,1}\le r_{0,1},\\
       f/N_F\ \le\ h_{\rm tr}:=\sum_{w\in A^6}u_w
          =\sum_{\substack{m\in A^3\\\chi|_{A^3}=1}}r_{m,\chi}
            \ \le f,\qquad
              h_{\rm tr}/c^3\le r_{0,1}\le h_{\rm tr}.
 \end{gathered}}                                                   \tag{T63}
\]
\(s\) 为任意带符号坐标置换。特别是第 86 轮真正的中心和与离散相位表在极限中**全都保留同一物理相支撑和同一物理局域谱**，见第 5 节。为得到该结论，关键在于第 3–4 节去掉跨整个圆的通量指示，同时不为无界点词支付随格距发散的普通二矩。

## 2　有界读数与相权

采用第 86 轮 [CUT (23)](../physical-confinement86/CUT.md) 与 [COMBINED §2–3](../physical-confinement86/COMBINED.md) 的自伴矩阵核 \(K_{m,\chi}\)。它在每一步平均 \(\Gamma^3\) 电缝，沿真实路径乘部分置换及模一相位，矩阵维数 \(f\)。对任何避开截口的单带插入 \(Y\)，可在其时间段内按真实路径插入 \(Y\)。则
\[
       \left|Z^{-1}\operatorname{Tr}
           (L_Y K_{m,\chi}^{n-b})-\Phi_{m,\chi}(Y)\right|
                 \le f\epsilon_N\|Y\|_\infty ,
     \qquad \epsilon_N=O_R(e^{-c_1 M\log d}).                     \tag{T64}
\]
\(Y\) 宽 \(b\)，\(n=Rd\)。对多带同时插入，右边为逐带幅度的积乘同一系数。证明与无插入的 (23) 相同。在 \(\mathcal E\) 上，逐步相位按有向周期望远镜相消，只剩 \(\overline{\chi(e)}\)。移动各步电扭曲只在空间截口边作平坦中心变换，\(Y\) 的真值不变。坏场闭链矩阵迹至多 \(f\)，仅支付一次 (T2) 的误差。核未要求半正。

[切线估计](TANGENT.md) 对 \(K_{m,\chi}\) 和 \(0\le Y\le1\) 适用，比较核为 \(T_{\pi m}E_1\) 乘矩阵范数上端，故 (T37) 右端乘 \(f\)，再加 \(f\epsilon_N\)。而 \(W_w(Y)\le f\mu_{\pi w}(Y)\)。按 [T38](TWIST.md) 和 [PHASE §2](PHASE.md) 的有界窗口提取，\(W_w\) 的推送塔为普通塔的平移不变子测度乘至多 \(f\)，各 \(\Phi_{m,\chi}\) 的极限均为有限正测度。故经 \(\Phi:\Omega\to X\) 得各 \(u_w,r_{m,\chi}\) 的非负性及傅里叶关系。这里 \(\Phi\) 不带下标时才指塔到字符空间的映射。坐标对称性在第 4 节传到真词后同 [TWIST §3](TWIST.md) 证明。

证明 \(h_{\mathrm{tr}}\) 下端时，只在普通无扭曲律中考虑全体有序交换四元组 \(\mathbf h\in F^4\) 的补后共轭类 \([\mathbf h]\)。设相权为 \(d_{[\mathbf h]}\)，均按原 \(\gamma\) 计，同样由塔提取。总和为 1。任选一个轴，固定其余三元组 \(\mathbf a\) 的同时共轭类。令 \(D=C_F(\mathbf a)\)。对每个 \(D\) 的不可约酉表示 \(\rho\)，以[第 86 轮 COMPONENTS](../physical-confinement86/COMPONENTS.md) 的有限标架核应用 (T6)、(T7)。故
\[
             \psi_\rho=\sum_{[h]\subset D}
                           \chi_\rho(h)d_{[h,\mathbf a]}\ge0 .
\]
角色列正交和 \(\Re\chi_\rho(h)\le\dim\rho\) 给
\[
    |C_F(h,\mathbf a)|d_{[h,\mathbf a]}
         \le |C_F(1,\mathbf a)|d_{[1,\mathbf a]} .
\]
四轴依次取单位，按**所有有序**四元组求和，左端是 \(f\)，右端为 \(N_F f d_{[1,1,1,1]}\)。而 \(h_{\rm tr}=f d_{[1,1,1,1]}\)，得所需下端。

最后 \(r_{m,\chi}\le r_{m,1}\) 由 \(u\ge0\)。要将 \(m\) 换成 0，可先对全体 \(e\) 求和，再按空间第一轴重读。其中一个 \(e\) 属新时间的电周期，求和使该项角色平凡。另两电周期原为旧 \(m\) 的两项，利用新时间所有系数非负，把它们改为零只增大这个和。再换空间第二轴即可。这是 [DUAL §3](../physical-confinement86/DUAL.md) 的有限傅里叶证明，此时对相权逐点作。由角色正交，\(\sum_{m\in A^3,\chi|_{A^3}=1}r_{m,\chi}=\sum_{w\in A^6}u_w\)，左边共 \(c^3\) 项且包含 \(r_{0,1}\)。得 (T63) 的余式。

## 3　先剥去有限商绕圈

为免与群 \(F\) 混淆，将真局域插入记为 \(Y\)，可复值，\(\|Y\|_\infty\le d^{C_Y}\)，不要求有格距一致的幅界。取三个不同轴 \(a,b,c'\)，在每轴选远离支架且留固定余量的站点镜面，支架置于开半圆内，记
\(Y_i=(\Theta_i Y)Y,\ Y_{ij}=\Theta_j(Y_i)Y_i\)，依此类推。镜面可取在不同位置，所有新旧拷贝互离。截口放在所需有限窗外。以下 \(o_N(1)\) 均在**固定 \(R\)** 先细化，有限次乘积和求和中的常数只取决于群和所选次数，所有误差均为 \(\epsilon_N\) 的固定正幂乘 \(d\) 的固定幂。

对任一实际中心扭曲 \(\eta\in\Gamma^6\) 和任一有限四元组类 \(\mathbf h\)，置
\[
  L^\eta_{[\mathbf h]}(Y)
    =\mu_\eta(\mathbf1_{\mathcal E}\mathbf1_{[\mathbf h]}Y).
\]
有常数 \(C_1\) 使
\[
       |L^\eta_{[\mathbf h]}(Y)|^8
                    \le C_1\mu(Y_{abc'})+o_N(1).                 \tag{T65}
\]
这里和下文的最终普通项非负，来自完整的一个普通镜对。

先沿 \(a\) 轴固定其余三元组 \(\mathbf t\)，令 \(D=C_F(\mathbf t)\)，并记
\[
        L^\eta_{\mathbf t,\rho}(Y)
             =\sum_{[h]\subset D}\chi_\rho(h)
                                L^\eta_{[h,\mathbf t]}(Y).
\]
由角色正交只需逐项控制这个量。有限框核按 \(\rho\) 读时间运输，其他三轴的实际磁面价用 \(\eta\setminus a\)。含 \(a\) 的扭曲可全部留到一次闭合，用平坦的 \(\Gamma\subset H\) 乘边。有限边分支、实际空间坏面、有限框选择和运输全不改变，因而闭合为保测酉变换，离散框坐标不动。取两臂核的 Hilbert–Schmidt 不等式，插入半臂与其伴随重新闭合，得
\[
 |L^\eta_{\mathbf t,\rho}(Y)|^2
          \le C\,\Re L^{\eta\setminus a}_{\mathbf t,\rho}(Y_a)
                       +o_N(1).
\]
空半臂的平方范数按 \(Z\) 归一至多 \(\dim\rho\)。镜对项为非负实数加 \(o_N(1)\)，因为去掉闭合后它是同一有限框半臂平方。将 \(\rho\) 诱导到 \(F\) 得 \(R_\rho\)，其限制到 \(D\) 含 \(\rho\) 至少一次。可直接看支在单位陪集的子空间。故右边还可增加为常数乘
\[
       \Re\sum_{[\mathbf t']\subset F^3}
           L^{\eta\setminus a}_{\mathbf t',
                   R_\rho|_{C_F(\mathbf t')}}(Y_a)
       =\Re\mu_{\eta\setminus a}
                      (\mathbf1_{\mathcal E}\chi_{R_\rho}(h_a)Y_a)
\]
再加 \(o_N(1)\)。三元组只在交换者的同时共轭类中求和。这里在每个 \(\mathbf t'\) 上分解表示，所有不可约重数非负。这个求和消去三条横轴的有限商限制。

换 \(b\) 轴作时间，剩余 \(\chi_{R_\rho}(h_a)\) 仅看新空间三元组。逐三元组用上一步的两臂不等式，这次只需平凡表示。因角色有界且三元组有限，得原量四次方至多
\[
     C'\Re\sum_{[\mathbf t'']} L^{\eta\setminus\{a,b\}}_{\mathbf t'',1}
                       (Y_{ab})+o_N(1)
       =C'\Re\mu_{\eta\setminus\{a,b\}}(Y_{ab})+o_N(1).
\]
此处求和只少了坏事件，按幅度上端吸收。最多剩一张扭曲薄片，用第三轴 \(c'\) 的 (T39) 即得 (T65)。对 \(\eta=0\) 也可照作，且可在第二轴后结束。没有在 \(L^\eta\) 本身上假设正性。

## 4　三次换轴消掉提升角色

任一坐标 \(a\) 作时间时，对 (T64) 在两半臂上用 Hilbert–Schmidt 不等式。因空半臂平方迹至多 \(fZ\)，
\[
 \begin{split}
   |\Phi^a_{m,\chi}(Y)|^2
       &\le f\Re\Phi^a_{m,\chi}(Y_a)+o_N(1),\\
   \Re\Phi^a_{m',\chi}(Y_a)&\ge -o_N(1)\qquad (\text{所有 }m').
 \end{split}                                                       \tag{T66}
\]
这一步适用于可能具有负根的自伴核 \(K_{m,\chi}\)。因为长度 \(n\) 恰可分成相等两臂，插入和空白两边都是 Hilbert–Schmidt 核。故第一行右边可将 \(m\) 改成对全部 \(m'\) 的和，只增加 \(o_N(1)\) 的误差。

将 \(a\) 的电角色写成三个分量 \(\chi_{ab},\chi_{ac'},\chi_{ad'}\)，\(d'\) 表示最后一根轴。每次换轴均按有向面解释角色，方向相反时取逆。对任一 \(F'\) 有纯有限恒等式
\[
 \begin{split}
   \sum_{m'}\Phi^a_{m',\chi}(F')
       &=g^{-3}\sum_w\overline{\chi(e_a(w))}\,W_w(F')\\
       &=\sum_{m_b} u(m_b)\,
                        \Phi^b_{m_b,\chi'}(F'),\qquad |u(m_b)|=1 .
 \end{split}                                                       \tag{T67}
\]
新电角色 \(\chi'\) 只在 \(ab\) 有分量，其余两项 \(\chi_{ac'},\chi_{ad'}\) 都含在新磁角色 \(u(m_b)\) 内。对 (T66) 先加上全部横向标签，再用 (T67)，按有限项 Cauchy 后在每个 \(b\) 轴项上用 (T66)。得
\[
       |\Phi^a_{m,\chi}(Y)|^4
          \le C\Re\sum_{m_b}\Phi^b_{m_b,\chi'}(Y_{ab})+o_N(1).
\]
此时换到 \(c'\) 轴，唯一剩下的 \(ab\) 角色完全属于其空间，电角色平凡。再作同一 Cauchy 和 (T66) 得
\[
 \begin{split}
   |\Phi^a_{m,\chi}(Y)|^8
      &\le C'\Re\sum_{m_{c'}}\Phi^{c'}_{m_{c'},1}(Y_{abc'})+o_N(1)\\
      &=C'g^{-3} f\Re\sum_{\eta\in\Gamma^6}
                         L^\eta_{[1,1,1,1]}(Y_{abc'})+o_N(1).
 \end{split}                                                       \tag{T68}
\]
最后一步用了 \(\sum_{\pi w=\eta}W_w=fL^\eta_{[1,1,1,1]}\)。按 (T65) 三次反射，镜面另选在全部旧拷贝的一侧，得
\[
        |\Phi^a_{m,\chi}(Y)|^{64}
             \le C''\mu(Y_{abc'a'b'c''})+o_N(1).                  \tag{T69}
\]
新旧三轴可重复，需让旧拷贝全部在新镜面的开半圆内。先固定原局部窗，在无限格的有限物理尺度上递推选择六个镜面和固定余量，最后取 \(R\) 足够大即可。\(W_w\) 由角色反演有同一估计，常数可变。

给真分离词 \(V\)，在嵌套格上取 \(Y=V-C_{V,j}\)。每个固定 \(j\) 时满足第 3 节的幅度条件。六次镜像产生 64 份互离的差，按 [T40](TWIST.md) 后同一棋盘论证，每份至少付一个 \(\delta_{j,J}\)，故 (T69) 右边的普通项至多 \(C_V\delta_{j,J}^{64}\)。先细化再扩盒后发送 \(j\to\infty\)，得到本页第 1 节的两份真词公式。对其余实点位，先取两份词之差，按 64 份拷贝分别展开，再用普通分离点连续性，和 [TWIST §2](TWIST.md) 一样完成。坐标置换在每份 \(W_w\) 中连同标架计数保持上同调自然性，故 [TWIST §3](TWIST.md) 的逐相证明给 \(u_{sw}=u_w\)。至此 (T63) 全证。

## 5　所有离散相位在同一相空间

对任何 \(D_0\le C\) 与对称双特征标 \(\vartheta\)，沿用 [FORMS (29)–(30)](../physical-confinement86/FORMS.md) 的方向约定，含插入时作同一有限线性组合。其相权为
\[
      h_{D_0,\vartheta}
        =\sum_{m\in D_0^3}\ \sum_{\chi|_{D_0^3}=\vartheta_m} r_{m,\chi},
        \qquad \vartheta_m(e)=\prod_{i=1}^3\vartheta(e_i,m_i).
\]
和中有 \(c^3\) 项，含 \((m,\chi)=(0,1)\)。由 (T63)，
\[
       \boxed{\qquad
        \frac{f}{N_F c^3}\le r_{0,1}
                       \le h_{D_0,\vartheta}
                       \le c^3 r_{0,1}\le c^3 f .
                   \qquad}                                        \tag{T70}
\]
尽管有限格定义可含非实相位，极限局部点表仍然为原普通相的正混合，归一后与原提取支撑完全相同。

以 \(K_{m,\chi}\) 的特征值 \(\lambda_i\) 算真词跃迁时，用 (T29) 的**偶时距** \(t=2s\)。\(L=R-2b\) 为偶，\(b\) 取正整物理宽。故权为
\[
          Z^{-1}|\lambda_i|^{Ld}|B_{ij}|^2,\qquad
                     z=(|\lambda_j|/|\lambda_i|)^d .
\]
两端留空步，零根不贡献。该正测度的 \(z^{2s}\) 矩由 (T64) 等于 \(\Phi_{m,\chi}((\overline{JV})\tau^{2s}V)\) 加固定物理盒中趋零的误差。两端点上端及紧性同 [T30](SPECTRAL.md)，偶矩在 \([0,1]\) 决定测度。于是极限为 \(\int r_{m,\chi}\eta_{\xi,V}\,d\gamma\)。特别 (T70) 的每个和都满足开窗双向检测。对单个 \(r_{m,\chi}\) 则只承诺上端。非平凡普通连通中心外的能级和不改变结论的解释，仍须保留跃迁权。

[PRESSURE](PRESSURE.md) 的逐扇区检验也可用于这些表。用 \(|\lambda_i|\) 计算各谱幂，按上述偶矩给 (T57)。对代理误差使用 (T69) 作用于一个镜对差的乘积，所有槽仍互离。真实带核的 \(\operatorname{Tr}|B^a|^p\) 上端为 \(f Z\)，因为部分置换矩阵乘积的迹绝对值至多 \(f\)，空白比较为 \(T_{\pi m}E_1\)。故 (T58)–(T61) 中把 \(B_*\) 改为 \(f B_*\) 即可。这个版本只需对每个提升标签扇区**内部**作热方差或外尾检验，允许各自减均值。没有从有限温度形状的共同无限空间压强推断各个相相同。

## 6　三个例子

* 对基本 \(SU(2)\)，\(F=A=1,\ C=\Gamma=\mathbf Z_2\)。\(r_{0,1}=p_{0,1}\in[1/8,1]\)。普通、全中心平均、\((-1)^{m\cdot e}\) 双特征标加权三表都读出相同的局域正谱支撑。
* 对 \(SO(3)\)，\(F=\Gamma=1,\ C=A=\mathbf Z_2\)，全程只读普通 Wilson 积分。\(r_{0,1}\) 是三条空间提升周期全零的相权，几乎处处至少 \(1/8\)。把六周期都置零再乘 8，或按 \((-1)^{m\cdot e}\) 加权，均保留所有支撑相。这里用**修补后的**六周期。
* 对 \(G=H\times F\) 的非连通情形，不必假设表示为直积上的可加作用。全平凡分支的相权下界使用 \(N_F\)，只靠四轴角色正性。此处未把有限商平坦场的普通全圆重数误认为真空相个数。若用三条空间有限商条件的 [T23](PHASE.md)，所付组合数则为 \(M_F\) 而非 \(N_F\)。
