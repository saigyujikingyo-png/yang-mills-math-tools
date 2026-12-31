# 同缝整数节点插值把纵整数二阶矩的截断推到指数尺度

2026-12-30，P1 同史条件推导。沿 [#313 N1–14](../physical-plateau313/Angle.md)，时间为 \(x\)，空间为 \((T,y,z)\)，三短边在预定正紧段，\(T\to\infty,\ \log(2+h_n)\le C_*T\)。\(p_x(i)=e^{x\mu_i}/Z(T,x)\) 读全部真实整数重数，\(k\) 为长边的真整数，实际动量 \(2\pi k/T\)。\(h\) 是沿长边的实际位移，\(h_n\) 保留作平台标记。以下常数对充分晚层和充分大的 \(T\) 一致。

存在 \(a,C>0\)，使
\[
 \boxed{\begin{aligned}
 1-E_{p_x}\cos(2\pi kh/T)&\le CTh^2+e^{-aT}|h|,\\
 p_x\{|k|\ge K\}&\le C T^3/K^2+e^{-aT}T/K,\\
 E_{p_x}\min(k^2,e^{2aT})&\le C T^3,\\
 E_{p_x}\big[|k|\,{\bf1}_{|k|>T^2}\big]&\le CT .
 \end{aligned}}                                                    \tag{B1}
\]
各处允许先统一减小 \(a\)。进一步存在 \(\varepsilon>0\)，对 \(0<p\le1+\varepsilon\) 有 \(E|k|^p\le C_p T^{3p/2}\)。第二行直接积分在截断矩会多出对数，第三行从第一行读取。第一行的误差只在 \(|h|\lesssim e^{-aT}/T\) 才可能超过二次项。第 6 节的 B14 给出完整 \(E k^2=O(T^3)\) 的短时充分条件。预定 \(x>2\) 后，每只充分大 \(m\) 的晚峰可用，峰心 \(x=1\) 的一般情形仍未得到完整二阶矩。

将 [#313 N11](../physical-plateau313/Angle.md) 的整数节点等距化，先给整条带缝迹一个复高斯上端。比较相邻两道缝，在所有整数节点控制差，再插值回斜率。只需把真整数的一阶尾矩放在上端，最后由 N9 与新估计取小将它吸收。

## 1　形变参数和实节点

取 \(c\) 在正紧段，\(S=cq\asymp T\)，先取 \(q\) 有理。保面积形变及其参数为
\[
 \phi=-1/(2q),\quad U=c e^\tau,\quad V=2S e^{-\tau},\quad
 w=q\tanh\tau,\qquad
 F_q(w)=\frac{D_\phi(U,V;y,z)}{Z(S,c)} .                          \tag{B2}
\]
此处 \(c\) 在比较中固定。令
\[
 g=-\tfrac12\log(1-w^2/q^2),\quad
 s=c e^g,\quad R=S e^{-g},\quad \theta=\frac{w}{q^2-w^2}.
\]
当 \(q-w\in\mathbb Z\) 且 \(|w|\le \rho T\) 时，取充分小的固定 \(\rho>0\)，有
\[
 F_q(w)= J_q(w)\,\chi_{R,s}(\theta),\quad
 J_q(w)= Z(R,s)/Z(S,c),\qquad
 \chi_{R,s}(\theta)=E_{p_s(R)}\cos(2\pi k\theta).                 \tag{B3}
\]
确实第一周期为 \((c\cosh\tau,c\sinh\tau)\)，第二周期 \((-S e^{-\tau},S e^{-\tau})\) 加 \(q-w\) 倍第一周期得 \((0,R)\)，且 \(sR=cS=UV/2\)。在 \(w=0\) 按普通长轴作时间，[N12](../physical-plateau313/Angle.md) 给
\[
 0\le 1-F_q(0)\le C e^{-bT}\operatorname{dist}(q,\mathbb Z)^2,
                         \qquad b>0.                              \tag{B4}
\]
若 \(q=j\) 为整数，\(F_j\) 为偶函数。反射第二普通坐标，把第一周期变为 \(-\tau\) 的第一周期，第二周期变为 \(-\tau\) 的第二周期的相反数再减 \(2j\) 倍新的第一周期。该整换基在所有实 \(\tau\) 都有效。

## 2　旁观谱给出的复高斯上端

在固定小复盘 \(|w|\le\rho T\) 内有
\[
                         |F_q(w)|\le C e^{C |w|^2/T}.             \tag{B5}
\]
证明分成实段和离实段两步。对实 \(|\tau|\le\rho_0\)，在节点有
\[
 D_\phi(U,V)\le Z(S,c)\exp(CT\tau^2).
\]
这由 B3 和普通两轴的对数割线界给出。若某中间点的 \(D_y\ge1/2\)，在此处应用 [N8](../physical-plateau313/Disk.md)，两侧取相邻节点，间隔 \(O(1/T)\)。按距离的反比加权消掉线性项，得整段 \(D_y\le Z(S,c)\exp(C T\tau^2+C/T)\)。低于 \(1/2\) 时用 \(Z(S,c)\ge1\)。这里及下文 \(D_y\) 均保留同一实际角 \(\phi\)。

接着在 [N1、N4](../physical-plateau313/Operator.md) 及 [N5](../physical-plateau313/Disk.md) 取 \(N=8\lceil T\rceil,\ \eta=y/N,\ M=C_0T\)。换 \(N\) 只改变热步长，N5 的长期指数率与步长无关。取实点为中心的共同固定盘，使用 N1 的解析压缩算子 \(A(\tau)\)，实径 \(A\ge0\) 且
\[
 \operatorname{Tr} A(u)^N=e^{-yM}D_y(u),\qquad
 \operatorname{Tr} A(u)^{N/4}=e^{-yM/4}D_{y/4}(u)\le e^{CT}.
\]
最后一式在稍宽实段按 N5 的实上端。非实点只对有限压缩 \(A_l=P_l A P_l\) 工作，\(P_l\uparrow I\) 为有限秩正交投影，避免直接认定 N1 在复点逐根配谱。

记 \(\|\cdot\|_p\) 为 Schatten 范数。实径上 \(\|A_l\|_{N/4}\le C\)，复盘内 \(\|A_l\|\le1\)。在一个统一缩小的盘上
\[
                        \|A_l(\tau)\|_{N/2}\le C .                \tag{B6}
\]
为核实这一插值，取上半盘内点 \(\tau\) 处实径的调和测度 \(\omega\)，缩盘使 \(\omega\ge1/2\)。令 \(p_0=N/4,\ p=p_0/\omega\)，在上半盘选全纯函数 \(\Omega\)，实部为实径的调和测度，\(\Omega(\tau)=\omega\)。单位 \(S_{p'}\) 对偶矩阵的非零奇异值记为 \(\beta_i\)，两侧酉矩阵固定。把这些奇异值换成
\(\beta_i^{p'(1-\Omega(\zeta)/p_0)}\)，得到全纯测试矩阵，零奇异值留零。实径边值的 \(S_{p_0'}\) 范数为一，圆弧边值的 \(S_1\) 范数为一。对与 \(A_l\) 的双线性迹配对用最大值原理即得 \(S_p\) 上端，因 \(p\le N/2\) 得 B6。函数有界，两端点可按调和测度零删去，下半盘同理。

由 B6，\(\operatorname{Tr} A_l^N\) 在缩盘局部有界，实径由紧算子在 \(S_N\) 中的有限压缩逼近收敛。正常族唯一性给整个缩盘
\[
               \lim_l \operatorname{Tr} A_l(\tau)^N
                               =e^{-yM}D_y(\tau).
\]
在 \(\tau=u+iv\) 取 \(A_l(\tau)\) 的酉三角化基 \(f_i\)，记
\(r_i=\langle f_i,A_l(\tau)f_i\rangle,\ d_i=\langle f_i,A_l(u)f_i\rangle\ge0\)。
实径上的一阶导自伴，Cauchy 界给 \(|r_i|^2\le d_i^2+C v^2\)。固定小常数 \(b_0>0\)。当 \(|r_i|\ge b_0\) 且 \(|v|\) 充分小时，\(d_i\ge b_0/2\)，所以
\[
 \sum_{|r_i|\ge b_0}|r_i|^N
 \le e^{C_{b_0}Nv^2}\sum_i d_i^N
 \le e^{C_{b_0}Nv^2}\operatorname{Tr} A(u)^N .
\]
末步用 Jensen。其余项之和至多 \(b_0^{N/2}\|A_l(\tau)\|_{N/2}^{N/2}\)，因取对角在 Schatten 范数中收缩，可用对角酉符号平均直接核实。由 B6 先选 \(b_0\) 充分小，使乘回 \(e^{yM}\) 后仍至多 \(e^{-T}\)，再定缩盘。令 \(l\to\infty\)，代入实段界和 \(|\tau|\le C|w|/T\) 得 B5。特别在较小实段，半径 \(\sqrt T\) 的 Cauchy 界给
\[
                  |F_q''(w)|\le C T^{-1}e^{C w^2/T}.             \tag{B7}
\]
B5 的复盘只对固定 \(\phi\) 使用。

## 3　比较附近两道缝的节点

固定目标 \(T,x\)。取 \(j\) 为整数，\(j=T/x+O(1),\ c=x+O(1/T)\)，比较 \(q=j+\delta\) 与 \(j\)，\(|\delta|\le1/4\)。下式右侧只读目标截面的热律
\[
        M_1=T^{-1} E_{p_x}\big[|k|\,{\bf1}_{|k|>T^2}\big]<\infty .
\]
有限性由 [#310 A1](../physical-longangle310/Axis.md)。对每个整数 \(|r|\le\rho_1T\)，有
\[
 |F_q(r+\delta)-F_j(r)|
     \le C|\delta|\,(1+M_1)\frac{1+r^2}{T}\,e^{C r^2/T}.          \tag{B8}
\]
\(\rho_1\) 取小于 B5 的半径系数。只需在 B3 的普通一侧令 \(q_v=j+v,\ w_v=r+v\)，在零和 \(\delta\) 之间移动，整换基系数始终为 \(j-r\)。下文撇号指 \(v\) 导数。直接得到
\[
 \begin{split}
 |g|&\le C(1+r^2)/T^2,\qquad |g'|\le C(1+|r|)/T^2,\\
 |(\log S)'|+|(\log s)'|+|(\log R)'|&\le C/T,\\
 |\theta|&\le C(1+|r|)/T^2,\qquad |\theta'|\le C/T^2,\\
 |\log(R/T)|+|\log(s/x)|&\le C(1+r^2/T)/T .                     \tag{B9}
 \end{split}
\]

**同标记的比较。** 在 \(R\asymp T\) 的普通轴上可按 [#310 L11–12 前的实支估计](../physical-longangle310/Shear.md) 及 [#308 Transfer (6)](../physical-rootmarks308/Transfer.md) 保纵整数计重配对，满足
\[
 |\partial_{\log R}\mu_i|\le C(T+|\mu_i|),\qquad \max_i\mu_i\le CT .
\]
只在实支存在导数处使用。也可逐段按有限角色行的排序比较，有限能窗外扩后才去混叠。半时长上端 \(Z(R,s/2)\le e^{CT}\) 给 \(E_{p_s(R)}|\mu|^a\le C_aT^a\) 对 \(a=1,2\) 成立。取固定大 \(D\)，则 \(\mu<-DT\) 上
\[
 E_{p_s(R)}\big[(1+|\mu|/T)^2+|k|\ ;\ \mu<-DT\big]\le e^{-T}
\]
由半时长 A1 和普通半时迹给出。沿 B9 的路径，单份归一热权 \(p_i\) 满足
\[
       |p_i'|\le C(1+|\mu_i|/T)p_i .                              \tag{B10}
\]
确实未归一的对数导有同一上端，再扣去平均。有限群排序后可先在有限窗上积分再放开，带标记项的绝对收敛可用半时 A1，带能量项用半时迹。对 \(\mu\ge-DT\) 的根，由 B9 末行送回目标截面，指数 \(s\mu\) 和对数分母的变化各至多 \(C_D(1+r^2/T)\)。于是
\[
 E_{p_s(R)}[|k|\,{\bf1}_{|k|>T^2}]
                  \le e^{-T}+C e^{C r^2/T}T M_1 .                \tag{B11}
\]
目标和附近节点使用同一阈值 \(T^2\)。无需对所有其他形状的一阶尾矩取上确界。

**普通迹比值的变化。** 对 \(L(a,b)=\log Z(e^b,e^a)\) 而言，\(|\nabla L|\le CT\)，梯度的 Lipschitz 常数至多 \(CT^2\)。纯二阶导数可在各自热轴上用对数一阶项和热方差直接控制，长轴也可用 \(Z(R/2,s)\le e^{CT}\)、长时 \(R\) 与首指数上端。混合项用 \(\partial_a L=s E\mu\) 及上述沿 \(\log R\) 的支变化率，分别给 \(O(T)\) 的支导数项和 \(O(T^2)\) 的协方差项。只求 Lipschitz 时沿实排支积分即可。因
\[
 \log J=L(\log c+g,\log S-g)-L(\log c,\log S)
\]
有 \(J\le e^{CT|g|}\) 及 \(|(\log J)'|\le C(T |g'|+T^2|g|/q_v)\le C(1+r^2)/T\)。分子分母的共同变化在这里消掉。

**真角部分的变化。** 写 \(1-\chi=\sum_i p_i(1-\cos(2\pi k_i\theta))\)。由 N9 和 B9，\(1-\chi\le C(1+r^2)/T\)。只改热权时 B10 给导数上端 \(C(1+r^2)/T\)，在低于 \(-DT\) 的部分用绝对尾。只改角时用
\[
 \begin{split}
 E_{p_s(R)}|k\sin(2\pi k\theta)|
 &\le 2\pi|\theta| E_{p_s(R)}[k^2\,{\bf1}_{|k|\le T^2}]
                  + E_{p_s(R)}[|k|\,{\bf1}_{|k|>T^2}]\\
 &\le C T(1+|r|)+C e^{C r^2/T}T M_1+ e^{-T}.
 \end{split}
\]
这里 N9 的截断 \(R^4\) 与 \(T^4\) 可按固定倍率互换。乘入 \(2\pi|\theta'|\)，合并 \(J\) 的变化并积分，得 B8。所有比较都可在普通迹上做，再在有理端点使用 B3。

## 4　从节点回到共同斜率

以 \(B7\) 和 \(F_j'(0)=0\) 估计 \(|F_j(r+\delta)-F_j(r)|\)，可知
\(f=F_q-F_j\) 在 \(r+\delta\) 的绝对值也受 B8 右侧控制。现在只在 \(w\) 上插值。记
\[
 \operatorname{sinc}z=\frac{\sin(\pi z)}{\pi z},\qquad
  G(z)= f(z)e^{-A z^2/T}\operatorname{sinc}(z/16)^8 .
\]
固定 \(A\) 大于 B5、B8 和上述 \(f\) 估计中的指数常数之和再加一。取小常数 \(d>0\)，令 \(L=\lfloor dT\rfloor\)。在矩形 \(\Re z=\delta\pm(L+1/2),\ \Im z=\pm dT\) 上
\[
 \left|\frac{G(z)}{\sin\pi(z-\delta)}\right|
 \le C\exp\big[-(A-C)(\Re z)^2/T+(A+C)(\Im z)^2/T
                                 -\pi|\Im z|/2\big]\le C e^{-b_1T}.
\]
确实在两竖边用 \(|\sin\pi(z-\delta)|=\cosh(\pi\Im z)\)，两横边用双曲正弦，\(d\) 可使正的虚部平方项不超过 \(\pi|\Im z|/4\)，且整矩形落在 B5 盘内。对 \(G(z)\sin\pi(u-\delta)/[(z-u)\sin\pi(z-\delta)]\) 取留数，得 \(|u|\le1\) 上
\[
 G(u)=\sum_{r=-L}^L G(r+\delta)\operatorname{sinc}(u-r-\delta)
                         + O(e^{-b_2T}) .
\]
落在节点可按连续性。误差函数全纯，零点导数有相同界。因阻尼因子在零为一且导数为零，实轴 \(|\operatorname{sinc}'(v)|\le C/(1+|v|)\)，八次因子足以使 B8 的多项式损失可和，故
\[
 |F_q'(0)|\le C|\delta|(1+M_1)/T+ C e^{-b_2T}.
\]
于是 [N8](../physical-plateau313/Disk.md) 的同一实线性项满足
\[
             |b|=q\,|F_q'(0)|/F_q(0)
                  \le C|\delta|(1+M_1)+ e^{-b_3T}.              \tag{B12}
\]
这里 \(b_3>0\)。取导的是固定缝的 \(w\)，没有在整条缝族的分母上求导。后者在实节点以外没有 B8 的上端。

## 5　原热时间上的吸收

实 \(0<h\le c_0/T\)，\(c_0\) 充分小。取
\[
 j=\lceil T/x\rceil+1,\quad s=T/j-h,\quad c=\sqrt{s^2-h^2},\quad
 S=sT/c,\quad q=S/c=j+\delta,\quad
 \delta=\frac{jh}{s-h},\quad \tau=\operatorname{arctanh}(h/s).
\]
则 \(w=\delta\le1/4\)，\(R=T,\ \theta=h/T\)，\(0<x-s\le C/T\)。先取 \(T,h\) 有理，\(q\) 有理，即使 \(c\) 无理也可用同一比例的实表延拓。由 B4 的 \(O(e^{-bT}\delta^2)\)、B12 和 N8，再用 \(\log J\le CT\tau^2\)，得到
\[
 1-\chi_{T,s}(h/T)
       \le C(1+M_1)Th^2+e^{-b_4T}h.
\]
原时刻 \(x\) 下每个非负亏量至多乘固定常数，因 \(\max\mu_i=O(T)\) 且分母用割线。对实 \(T,h\) 可先用有理逼近。固定层和紧形状上，保标记有限窗及半时 A1 给一阶矩连续性，阈值 \(T^2\) 碰到整数时从 \(T\) 的右侧逼近即保持严格不等号。也可先在有理 \(T\) 上完成下述吸收，最后仅将不含 \(M_1\) 的角估计按连续性延伸。

对 \(K\ge K_0T^2\) 在 \([0,T/K]\) 平均位移，取 \(K_0\ge1/c_0\)，结合原 N9 和 A1 的二阶版，有
\[
 p_x\{|k|\ge K\}\le C\min\left\{
 \frac{T}{K},\quad
 \frac{(1+M_1)T^3}{K^2}+e^{-b_5T}\frac{T}{K},\quad
 \frac{e^{B T}}{K^2}\right\}.                                    \tag{B13}
\]
其中 \(b_5>0,\ B\ge1\)。在 \(K=T^2,2T^2,\ldots\) 的二进块上求 \(M_1\)。小于 \(K_0T^2\) 时 N9 仅付常数。大于 \(e^{(B+1)T}\) 时末项求和为 \(O(e^{-T})\)。其余 \(O(T)\) 块中，令 \(K=2^lT^2\)，每块费用至多
\[
 C\min(1,(1+M_1)2^{-l})+C e^{-b_5T}.
\]
故 \(M_1\le C[1+\log(2+M_1)]\)，给 \(M_1\le C'\)。回代得 B1 第一、四行，较大 \(h\) 用原 N9，负号用反射。第二行用同一平均，第三行用
\[
 1-\frac{\sin(2\pi u)}{2\pi u}\ge c\min(1,u^2)
\]
在 \(K=e^{aT}\) 读取，先选 \(a<b_5/2\) 并小于角估计的指数率。由同一平均也有 \(E\min(k^2,K^2)\le C T^3+C e^{-b_5T}T K\)，不必将第一行中的率先降为 \(a\)。

取 \(L=e^{aT}\)，第四行以外还可用 B13 在 \(K\ge L\) 求得
\[
 E[|k|\,{\bf1}_{|k|>L}]\le C T^3 e^{-aT}
                 + C T^2 e^{-b_5T}+C e^{-T}\le e^{-a_1T}
\]
其中 \(a_1>0\)。在此尾部用 Hölder 与 \(E k^2\le e^{BT}\) 插值，任意 \(0<\varepsilon<a_1/(B+a_1)\) 可使 \(1+\varepsilon\) 阶矩尾仍指数小。在截断内用 B1 第三行即得所述完整低阶矩，较小阶由单调性。

## 6　完整二阶矩的一条短时充分条件

对预定 \(0<\eta<\min x/4\)，存在 \(\epsilon_\eta>0\)。若同一层的目标盒满足
\[
 \frac{\log(2+h_n)}{T}\le\epsilon_\eta,\qquad
 \sup_{|u-x/2|\le\eta}\ a_n(u,y,z)\le\epsilon_\eta,\qquad
 a_n(u,y,z)=\max_i\mu_i(u,y,z),                                  \tag{B14}
\]
则有
\[
          |b|\le C|\delta|,\qquad
          1-E_{p_x}\cos(2\pi kh/T)\le CTh^2,\qquad
                      E_{p_x}k^2\le C T^3.                        \tag{B15}
\]
\(a_n\) 是以长边作时间、三短边作空间的普通首指数。B14 只用普通谱。可以把它换为更直接的条件，在 \(U\) 近 \(x\)、\(V\) 近 \(2T\) 的一个预定相对邻域内，斜矩形 \(D_0(U,V)\le Z(T,x)\exp(\epsilon T)\)，\(\epsilon\) 对该邻域充分小。以下先证明两项辅助估计。

### 6.1　斜切口的一阶绝对矩

在固定短时段 \(u\asymp1,\ L\asymp T\) 的斜口 \(D^0(u,L)\)，纵整数记 \(l\)。有
\[
             E_{D^0(u,L)} |l|\le C T^3 .                         \tag{B16}
\]
只需多项式界。由 [#310 L11](../physical-longangle310/Shear.md) 取足够小的固定短时，再用 [A4](../physical-longangle310/Axis.md)，对每个固定 \(p\) 有
\(\sum_{l_i\ne0}|l_i|^p e^{u\mu_i^D(L)}\le e^{C_p T}\)。
[L1](../physical-longangle310/Pressure.md) 的首指数下端给 \(D^0(u,L)\ge1\)。

为给出需要的归一尾界，在 [#312 Tilt (3)](../physical-angleshift312/Tilt.md) 取 \(F=D,\ G=Z,\ \kappa=1/2\)，\(Q=\lceil L/u\rceil,\ t=L/Q,\ -c_*/T\le v\le0\)。原口短时 \(s=t(1+v)\) 的角为 \(-v/Q\)，第二行原口长时 \(L(1+v)\)，短空间边 \(t(1+2v)\)，角为 \(Qv/(1+2v)\)。由 Tilt (6) 证明里紧截面的一时二阶矩及 L1，第二行去缝的相对亏至多 \(C Q^2v^2\)。具体地，其余时长用首指数，再在分母留同一份首根。取 \(c_*\) 充分小，第二行的带缝迹至少 \(1/2\)。

两行另一侧为普通热轴、同一缝、同一空间，时间分别 \(t/2,\ t(1+2v)/2\)。用 [CH3–5](../physical-rootmarks308/Chirp.md) 的旁观轴论证，第一行至少为第二行乘 \(e^{-CT|v|}\)。这里移动普通时间，模上端直接由去缝的普通矩形给出，旁观时间 \(w\ge w_*>0\) 的复上端为 \(C_{n,T,w_*} e^{CTw}\)，实半时上端为 \(e^{CT}\)，均与分母无关。故原 CH4 和 CH5 的证明原样适用。两行原口无缝迹对数差为 \(O(T|v|)\)，由 L1、A4 和两向凸割线。补时到 \(u\) 的乘数有界。由此
\[
       1-E_{D^0(u,L)}\cos(2\pi l\theta)\le C T^2|\theta|
\]
对 \(0\le\theta=-v/Q\le c_*/(TQ)\) 成立，大角用平凡界。角平均给尾 \(CT^2/K\)，到 \(e^{C_2 T+T}\) 的二进块只有 \(O(T)\) 个，更远处用上述二阶粗界。这证 B16。

### 6.2　复小盘上带一次整数权的绝对振幅

写 \(B_l(U,V)=\sum_{l_i=l}e^{U\mu_i^D(V)}\)，这里零标记也不扣平台。在 \(U\) 的实部处于固定正紧段、\(\Re V\asymp T\)，
\(\Delta=|\Im U|+|\Im V|/T\) 充分小时，
\[
 \sum_l(1+|l|)|B_l(U,V)|
    \le C T^3 e^{CT\Delta^2}D_0(\Re U,\Re V)+e^{-T}.             \tag{B17}
\]
全纯振幅本身可用 [#312 Tilt (5)](../physical-angleshift312/Tilt.md)，此处要使增长率只增加 \(O(\Delta^2)\)。以下复参数只取一维直线。若 \(\Delta>0\)，写
\[
 U(\zeta)=\Re U+\zeta\,\Im U/\Delta,\quad
 V(\zeta)=\Re V+\zeta\,\Im V/\Delta ,
\]
在 \(\zeta=i\Delta\) 读数，实直径保持正紧倍率。若 \(\Delta=0\)，B16 即够。

在有限模数 \(Q\) 的余类 \(\xi\) 取最小绝对值代表，作 N1。具体取 \(N=8\lceil T\rceil\)，第 \(m\) 个幂和为该行的
\[
         e^{-C_0T m/N}B_{[\xi]}(m U(\zeta)/N,V(\zeta)).
\]
这里 \(B_{[\xi]}\) 用有限 Fourier 投影，角只插入一次。核对 N1 的模界如下。总行无缝，沿 \(U\) 或 \(V\) 各自复化均按实部上控。在略宽相对盘上，\(m\ge N\) 时无缝实迹至多 \(\exp(C T m/N)\)，由 L1 及固定短时 A4 延长。较小 \(m\) 只需逐个有限上端。单个有理缝在 \(V\) 复化时按分母 \(p\) 交换两斜轴，去缝后上控为斜时 \(\Re V/p\)、斜空间 \(pm U/N\) 的迹，沿后者延长有几何界，可依赖 \(Q,n,T\)。沿 \(U\) 复化直接去缝。按 [N5 §1.3](../physical-plateau313/Disk.md) 的两向 Chebyshev 展开，在同一固定相对内盘取得联合全纯和上述各自的几何界，因椭圆只取决于相对盘。取 \(C_0\) 大于总行指数率。各余类行列式按实径阶乘界和复矩形几何界延拓，其积为总行，各自继承总行的无零单位盘。这给 N1 及其统一算子范数界。

记所得算子为 \(A_\xi\)。除实谱
\(\exp[(U(\zeta)\mu_i^D(V(\zeta))-C_0T)/N]\) 以外只允许补零。任一有限压缩在实直径满足
\[
       \|A_{\xi,l}\|_{N/4}\le C(1+|\xi|)^{-16/N},
\]
因在四分之一时长有第 4 阶粗矩，且 \(|\xi|\le |l_i|\) 在该余类成立。对 \(\xi=0\) 用实总迹。B6 的调和测度插值在内盘给
\(\|A_{\xi,l}\|_{N/2}\le C(1+|\xi|)^{-8/N}\)。
再按 B5 的三角化证明处理。小于 \(b_0\) 的对角特征值在乘回减法后共至多
\[
        e^{C_0T}b_0^{N/2} C^{N/2}(1+|\xi|)^{-4}.
\]
取 \(b_0\) 足够小，按 \(1+|\xi|\) 加权后所有余类总共至多 \(e^{-T}\)。其余项各行至多 \(e^{CT\Delta^2}B_{[\xi]}(\Re U,\Re V)\)，再按 \(1+|\xi|\) 求和用 B16。先放开有限压缩，再令 \(Q\) 趋于无穷，对任意有限组真整数取极限，实直径的绝对收敛和正规族保证所取全纯代表正确。有限组取尽得 B17。即便只对固定有理角使用，亦可使 \(Q\) 始终被两角的分母整除，直接用有限和的 B17。

### 6.3　让插值余项带上缝差

取 \(q_v=j+v,\ |v|\le1/4\)，在 B2 中记
\(U_v=c\exp(\operatorname{arctanh}(w/q_v))\)，
\(V_v=2c q_v\exp(-\operatorname{arctanh}(w/q_v))\)。
对 \(|w|\le\rho_2 T\)，\(\rho_2\) 充分小，在 \(v\) 的任一固定小复邻域内都有
\[
  |\Re U_v-x|\le \eta/2,\qquad
  \Re V_v\asymp T,\qquad
  \Delta\le C(1+|\Im w|)/T .
\]
由 B14，在此范围 \(D_0(\Re U_v,\Re V_v)\le C\exp(C\epsilon_\eta T)\)。确实在比例 \(\Re V_v/U'\) 为整数的相邻两点 \(U'\)，用 [SECOND (7)](../../2026-12-13/physical-shift87/SECOND.md) 去缝上控为 \(Z(\Re V_v,U'/2)\)，短时一的普通迹为 \(h_n+O(1)\)，余时付首指数。两点间用斜时间对数凸性。

比较 \(F_q(w),F_j(w)\)，先在 \(U_\delta,V_\delta\) 固定形状改真缝，两个相位相差至多 \(2\pi |l|\,|\phi_q-\phi_j|\)。再固定 \(\phi_j\) 改形状，在 \(v\) 的固定小复圆上用 B17 无权部分及 Cauchy 控制实 \(v\) 导数。分母仅在实 \(v\) 上比较，其倒数至多一，对数导数有固定界。于是
\[
 |F_q(w)-F_j(w)|\le C|\delta|\, T^3
                \exp(C\epsilon_\eta T+C|\Im w|^2/T).             \tag{B18}
\]
若用 B15 后的斜矩形比值条件，\(Z(S,c)\) 与 \(Z(T,x)\) 只差固定倍率，故同样成立。这里只改实角，未将无穷 Fourier 和延至复角。

重做 §4。先增大阻尼常数 \(A\)，再固定 \(d>0\) 保证整矩形在 B18 范围内，最后取 \(\epsilon_\eta\) 小于轮廓衰减率除以 \(2C\)。B18 使余项及其一阶导都至多 \(C|\delta|e^{-b_6T}\)。节点部分仍按 B8，并用 §5 已得 \(M_1\le C\)。所以 \(|b|\le C|\delta|\)。代入 §5 得 B15 前两式，令 \(h\to0\) 用非负项 Fatou 即得第三式。

**原峰能核实的区域。** 对 [A277.9](../physical-peakrelay277/README.md) 任一足够晚的峰，\(y=z=1\)。若 \(x\) 在预定的 \(2<x_-\le x\le x_+<\infty\)，可预取 \(\eta>0\) 使 \(x/2-\eta\ge1\)。逐轴压强单调给
\(a_n(u,1,1)\le u\,a_n(1,1,1)\)，而 \(a_n(1,1,1)\sim 1/m\)、\(\log(2+h_n)/T\sim1/m\)。B14 的常数先按 \(\log(2+h_n)\le T\) 和固定短边范围选取，与 \(m\) 无关。故先取 \(m\) 充分大再取晚峰，可用完整 B15。此论证在 \(x=1\) 需要 \(u\) 近 \(1/2\) 的额外上端。压强单调无法向短边反推这个上端。

## 7　完整矩失效的共同检验

若有同史反例列 \(E_{p_x} k^2/T^3\to\infty\)，则对任一预定的充分小相对邻域，存在固定 \(\gamma>0\)，每个充分晚的目标旁必有一只该邻域内的斜矩形
\[
                     D_0(U,V)> e^{\gamma T}Z(T,x)
\]
其中中心为 \((x,2T)\)。这由 §6.3 的比值条件直接得出。与此同时存在 \(0<c<D,\ B'>a\) 和每个目标上的 \(e^{aT}\le K\le e^{B'T}\)，使
\[
 \frac{K^2}{T^2}\ p_x\{K\le |k|<2K,\quad cT\le w_i\le DT\}
                  \longrightarrow\infty ,                       \tag{B19}
\]
此处 \(w_i=\max\mu-\mu_i\) 是归首能量。确实 B1 排去 \(|k|<e^{aT}\)，A1 的四阶版排去 \(|k|\ge e^{B'T}\)，半时长二阶版排去 \(w_i>DT\)，上端常数依次取大即可。再用 [#310 A2](../physical-longangle310/Axis.md) 取 \(c\) 充分小，\(w_i<cT\) 无此大整数。剩余 \(O(T)\) 个二进块取贡献最大者得 B19。特别地，若所有固定阶热矩共用指数率，则可用任一固定高阶直接排去 \(|k|\ge e^{aT}\)，B1 立即给出完整矩。没有假设该共同指数率已经成立。

## 8　两项障碍与物理边界

第一项只检验角亏。取整数 \(T\ge24,\ K=2^{2T}\)，在 \(k=\pm K\) 平分总质量 \(2^{-3T}\)，余量在零。特征函数逐点为正，且
\[
 1-\chi(h/T)\le 20\cdot 2^{-3T} K |h|/T\le 2^{-T}|h|,\qquad
 E\min(k^2,2^{2T})\le T^3,\qquad E k^2=2^T .
\]
这说明保留指数小线性项时，不能仅从 B1 直接令 \(h\to0\)。

第二项只检验 §4 的插值损失。令 \(\sigma=e^{-T}\)，
\[
 d_\delta=-\frac{\sin(\pi\delta)}
         {\sqrt{\sin^2(\pi\delta)+\sigma^4}},\qquad
 H_\delta(w)=1+\sigma d_\delta
             [\sin\pi(w-\delta)+\sin\pi\delta].
\]
有 \(H_0=1,\ H_\delta(0)=1\)，实轴为正。因
\(-T+\pi|\Im w|\le \pi^2|w|^2/(4T)\)，有 B5。每个节点 \(r+\delta\) 的值不超过一，距一至多 \(\pi\sigma|\delta|\)，满足 B8 的尺度。代入 \(w=(j+\delta)\tanh\tau\)，对数的二阶导绝对值至多 \(C T^2\sigma\)。然而 \(\delta=\sigma^2\) 时 \(|H_\delta'(0)|/|\delta|\gtrsim e^T\)。所以用实斜率下支撑、B4、B5 和 B8 这些标量估计仍要处理遗漏的高频。两个例子都没有真实双向谱、同缝换基或 Wilson 输入。它们没有反驳完整二阶矩。

**同一历史与限序。** 沿 [A277.1–5](../physical-peakrelay277/README.md) 及 [#308 CH1–7](../physical-rootmarks308/Chirp.md) 的四维各向同性纯基本表示 \(SU(2)\) Wilson 历史。正向边用概率 Haar，负向边取逆，正面权一次 \(\exp[-\beta_{\rm W}(1-\operatorname{ReTr}U_p/2)]\)。保留真实时间键、完整 Gauss 迹、整数重数、通量、真平移和指定支撑相。各行依实际四体积作公共减法。先定每个有限物理菜单、实形状的有理逼近、共同分母、能窗和余量，沿原提取在外盒取相容整步加细，再扩外盒。斜切保留两步、同奇偶层和半面正核。复盘、有限群取尽和长边极限只在由此取得的同一实表上使用。每只峰先固定足够大 \(m\) 再取充分晚的层，最后才可对角增大 \(m\)。本文没有验证普通 S1、排除 A277.4 或证明单尺度 32、指定相共同正隙。

紧致 \(U(1)\) 需保留平坦角和电磁通量。三色 Maxwell 纵模 \(E=2\pi/L\) 在 \(L=Y\) 给 \(YE=2\pi\)，固定 \(Y\) 后 \(L\to\infty\) 给零，B1 和 B15 都容许这种低模。Banks–Zaks 与热边界 \(\mathcal N=4\) 若四轴同比热迹有界，就缺少峰的发散前件，且物质及自旋结构的斜切正性需另核。三维 Ising 解禁闭临界路径固定 \(Z_c=1/T_c\) 后 \(Z_c/u_n\to0\)，没有三根正紧短边的同史伸缩。

**复算。** 从项目根目录运行 \(\mathtt{python3\ -IB\ angle.py}\)。标准库精确核对 6,786 组整数节点、反射及偏导，3,087 组目标热时与位移，408 组二进求和，25 项极端尾检验。浮点核对 432 个非对易矩阵实例、90 组阻尼插值和 220 个遗漏模式的节点。插值导数除去 \(\delta/T\) 后的最大绝对误差约 \(2.23\cdot10^{-15}\)。这些测试不验证无限维延拓、原作用或物理极限。
