# 电通量次指数的两向证明

## 1　物理表和定时

先取 \(SU(2)\) 基本表示。三维空间周期 \(L_i\ge4\) 不要求为偶数，
\(V=\prod_iL_i,\ L=\max_i L_i=h^{-o(1)},\ h=\beta^{-1/2}\to0\)。
记 \(O_*(h^b)\) 为上端允许乘 \(L,1+|\log h|\) 的固定多项式，
\(P(L)\) 表只含 \(L\) 的正多项式，逐处可变。取原始时间格步。
[真实转移 (1002)](../small-flat71/TRANSFER.md) 在全空间边表上记为 \(B_h\)，物理转移为 \(\Pi B_h\Pi\)，保留每个站点的 Gauss 正交投影。\(\lambda_0,\psi\) 是正的首值和归一首向量。电归一每边只取一次，故 \(\psi\) 同时是 \(B_h\) 的首向量。令
\[
 \omega(v)=2\operatorname{arsinh}(\sqrt v/2),\qquad
 F_0=3\sum_{p\ne0}\omega(\ell_p),\quad \Lambda=e^{-F_0},
 \quad \kappa=h^{2/3}V^{-1/3},\quad E=\kappa E_0 .
\]
格动量取 \(p_i=2\pi n_i/L_i\)，\(\ell_p=\sum_i(2-2\cos p_i)\)。
\(E_0\) 是归一实迹度量下的慢算子
\(-\Delta/2+\frac12\sum_{i<j}|[x_i,x_j]|^2\)
在三份李代数上的最低能量。由 [REDUCE (12)](../spatial-shape72/REDUCE.md) 取一阶，
\[
                  -\log(\lambda_0/\Lambda)=E+O_*(h^{4/3}).
                                                               \tag{1}
\]

设 \(H_{i,y}\) 为第 \(i\) 方向每一根平行线的绕圈，令
\[
 b_i(X)=\frac{L_i}{V}\sum_y \arccos(\operatorname{ReTr}H_{i,y}(X)/2),
 \quad U_i(t)=2\Phi_i(2t),\qquad 0\le t\le\pi .
\]
\(\Phi_i\) 见 [AXIS (1)–(3)](../spatial-flux76/AXIS.md)。
定义两份积分
\[
 S_i=\frac{\sqrt V}{L_i}\int_0^\pi\!\sqrt{2U_i(t)}\,dt,\qquad
 T_i=\frac{\sqrt V}{L_i}\int_0^\pi\!\frac{dt}{\sqrt{2U_i(t)}} .
                                                               \tag{2}
\]
在 \(s=t/\pi\) 记号下就是 [PIN (P1)](../small-bridge77/PIN.md) 的整条路径。用 \(c\,t/L_i\le U_i(t)\le P(L)t\) 于 \(t\le\pi/2\)，另一半对称。
\(T_i\) 是沿**完整**无偏势的定时，端点无须截掉。

对三轴中心平移的非平凡特征标 \(\chi\)，记 \(\mathcal I_\chi\) 为取负号的轴，
\(\lambda_\chi\) 是该扇区首值。则有
\[
 \boxed{\quad
  -h\log(1-\lambda_\chi/\lambda_0)
       =\min_{i\in{\cal I}_\chi}(S_i-E T_i)+O_*(h^{7/10}) .
       \quad}                                                     \tag{3}
\]
因主作用至少为 \(1/P(L)\)，左式也可用 \(-h\log(-\log(\lambda_\chi/\lambda_0))\)。
对于固定长宽形状和一般矩形，右边均须使用各自格上的 \(S_i,T_i\)。

## 2　变号割与上端

先只看一轴，写 \(s=\min(b_i,\pi-b_i)\)。
从 [FRAME](../small-coulomb77/FRAME.md) 和 [SCHUR (S1)–(S2)](../small-coulomb77/SCHUR.md)
取 \(\rho=7/15,\ r_0=h^\rho,\ \phi(X)=a(s(X))\)。活跃区为 \({\cal A}=\{s>r_0\}\)，
\[
 a(v)=\frac{\sqrt V}{L_i}\int_{r_0}^{v}
       \sqrt{2(U_i(t)-E-h^{47/50}/t)}\,dt\quad(v>r_0),\qquad
 a(v)=0\quad(v\le r_0).
\]
对称核 \(K=B_h\cosh((\phi(X')-\phi(X))/h)\) 在双活跃区范数至多
\(\Lambda e^{-E-c h^{47/50}}\)，全核至多 \(e^{P(L)}\)。
令 \(u=e^{\phi/h}\psi\)。首态方程的实部，或分别交换两端再平均，给出精确等式
\[
                 \lambda_0\|u\|^2=\langle u,Ku\rangle .
\]
虽然 \(B_h\) 保持物理子空间，乘点态核的操作直接在原全表上使用。非活跃区上 \(u=\psi\)。
把混合项和双非活跃项用全核上端，利用 (1) 可得
\[
             \|u\|\le h^{-1}e^{P(L)} .                            \tag{4}
\]
这里用 \(\Lambda^{-1}\le e^{CV}\)，不能以绝对小的格误差替代 (S2) 的相对估计。

用 \(\psi\prod_{i\in{\cal I}_\chi}\operatorname{sgn}(\pi/2-b_i)\) 作试向量。
变号面 Haar 零测，因为固定其他边后，一根线上留一条 Haar 边即有连续角分布。
中心变换把相应的 \(b_i\) 换成 \(\pi-b_i\)，且不动其他两角。该向量物理且在指定特征中。
两点间总号改变必有一轴改变。对该轴，整圈角与 \(a\) 的 Lipschitz 界给
\[
 \phi(X)+\phi(X')\ \ge\ 2a(\pi/2)-P(L)\operatorname{dist}(X,X') .
\]
于是按轴求和，用换权后的 (4)，及
\(\|B_h\exp(P(L)\operatorname{dist}(X,X')/h)\|\le e^{P(L)}\)
的行和估计，得
\[
  1-\lambda_\chi/\lambda_0\le
     h^{-2} e^{P(L)}\sum_{i\in{\cal I}_\chi} e^{-2a_i(\pi/2)/h}.       \tag{5}
\]
上述行和用一半电价吸收一次距离，另一半逐边归一。长电步亦包含在内。

对 (5) 中的权积分，直接逐段比较
\[
 \big|\,2a_i(\pi/2)-S_i+E T_i\,\big|
 \le P(L)\left(r_0^{3/2}+E\sqrt{r_0}
             +\frac{E^2+h^{47/50}}{\sqrt{r_0}}\right)
       =O_*(h^{7/10}) .                                             \tag{6}
\]
确实，两端各删掉原作用 \(O_*(r_0^{3/2})\) 和线性项 \(O_*(E\sqrt{r_0})\)。保留区有 \(E+h^{47/50}/t=o(U_i(t))\)。先按 Lipschitz 付 \(h^{47/50}/t\) 除以 \(\sqrt{U_i(t)}\)，再将 \(E\) 的二次项按 \(E^2 U_i(t)^{-3/2}\) 支付。核心两个幂是 \(3\rho/2=7/10\) 和 \(47/50-\rho/2=53/75\)，均严格大于 \(2/3\)。由 (5)–(6) 得到 (3) 左边的下界。

## 3　原场桥与回收

取 (2) 中的一轴 \(i\)，令 \(\xi_i\) 在该方向的中心缝乘 \(-1\)，其他方向不变。用
[GATES (1274)](../small-shape77/GATES.md) 的端点集合
\({\cal G}_1,{\cal G}_{\xi_i}\)。对这些集合的任意两真端 \(X,Y\)，用
\[
                         n_i=2\lceil h^{-1/2}\rceil+\lceil T_i/h\rceil .
\]
由 [GATES (1276)](../small-shape77/GATES.md)，外端在积分规下各可写成
\[
        \exp(c+v)\Gamma,\quad
        c\in\ker C_{\Gamma},\quad
        |c|\le P(L)h^{2/3},\qquad |v|\le P(L)h .
\]
这里 \(\Gamma\) 为该路径相应首尾的常边场。先在中心缝规使用 (1276)，再用固定规将中心缝摊成各边相等，故常模变换到相应点的旋度核。对每个外端保留各顶点半径 \(h\) 的规变球，所增扰动可全给 \(v\)，两球的负对数乘 \(h\) 仅为 \(O_*(h)\)。端点的规变互相独立，因为 \(\Pi^2=\Pi,\ \Pi B_h=B_h\Pi\)。所有中间片仍按完整 Haar 积分。

[PIN (P4)–(P9)](../small-bridge77/PIN.md) 和
[KERNEL (K1)–(K12)](../small-bridge77/KERNEL.md)
是对这两个外端的统一下界。其关键是让相邻二次型的横向频率按实际路径变化，并只在两端外的区段沿真实平坦曲线修正核方向的二次偏离。由 (K1) 直接有
\[
 \frac{(\Pi B_h^{n_i}\Pi)(X,Y)}{\lambda_0^{n_i}}
 \ge \psi(X)\psi(Y)
   \exp\!\left(\frac{-S_i+E T_i-O_*(h^{7/10})}{h}\right).             \tag{7}
\]
为核对真空因子，(K1) 原用 \(\Lambda^{n_i}\) 作分母。换成真空后的速率增加
\(hn_i(E+O_*(h^{4/3}))=E T_i+O_*(h^{7/6})\)。
再用 \(\log\|\psi\|_\infty\le C V(1+|\log h|)\)，将两端的首函数放回不改变误差幂次。此处用 (1) 是得到次指数的必要步骤。

取 \(\chi(\xi_i)=-1\) 和该特征的归一首矢 \(f\)，令 \(d\mu=\psi^2dX,\ v=f/\psi\)。
[COUNT (1246)](../small-shape76/COUNT.md) 给
\(\mu({\cal G}_1),\int_{{\cal G}_1}|f|^2dX\ge7/64\)。其高谱子空间条件已经由 (5) 满足。
在同一时间的 Dirichlet 型 [COUNT (1247)](../small-shape76/COUNT.md) 中留一对集合。
将第二个端点变回单位井，得到
\[
 \begin{split}
 n_i(1-\lambda_\chi/\lambda_0)
 &\ge \frac12
   \exp\!\left(\frac{-S_i+E T_i-O_*(h^{7/10})}{h}\right)
   \int_{{\cal G}_1^2}|v(X)+v(Y)|^2d\mu(X)d\mu(Y)\\
 &\ge (7/64)^2
   \exp\!\left(\frac{-S_i+E T_i-O_*(h^{7/10})}{h}\right).
 \end{split}                                                       \tag{8}
\]
两点平方交叉项积分为 \(2|\int_{{\cal G}_1}v\,d\mu|^2\ge0\)。\(h\log n_i=O_*(h)\)，遂得 (3) 的另一向。

若只接准确端点内桥，也可将 [GATES (1275)](../small-shape77/GATES.md)
两端取 \(s_*=0,\rho=7/15,\sigma=0\)，各在端球积分。短帽在 (7) 的速率代价至多 \(O_*(h^{7/10})\)，对 \(n_i\) 作相应的整数增加，额外的真空项非负。此为备用的开接法，两种证明不相加。

