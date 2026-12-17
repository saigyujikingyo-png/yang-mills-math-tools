# 只取原圆两片边缘的有符号差

本页给 [近片判据](NEAR.md) 两个替换入口。第一项只需一个指定的核比读数。
第二项允许把静态分支的共同偏移按起始片消去。
都没有断言所需的真实上端已经成立。

## 1　一个非负的标量

同一普通 \(R\) 圆上记
\[
 p_j(z,x)=K_j(z,x)K_{R-j}(z,x)/Z,\qquad
 u_j(z,x)=K_{j+\delta}(z,x)/K_j(z,x),\qquad
 B_j=\int(p_{j+\delta}-p_j)\log u_j .
\]
这里 \(B_j\) 是标量，与粗化各层的带记号分开使用。
只在有限格上推导。实际 Wilson 的正时核在紧空间上连续严格正。
在 [THREE (94)](../physical-speed94/THREE.md) 的 \(V_j^\theta\) 中
把两个比同乘 \(e^\theta\)。因
\[
 \int_\mathbb R\left[
    \tanh((t+\theta)/2)-\tanh(\theta/2)\right]d\theta=2t ,
\]
有 \(2B_j=\int_\mathbb R V_j^\theta\,d\theta\)。
故 \(2j+\delta\le R\) 时 \(B_j\ge0\)，反之 \(B_j\le0\)。
不需要积分域有与格距无关的尾界。

对两带旧、新空臂 \((\ell,d+\delta),(\ell+\delta,d)\)，
按 [NEAR §1](NEAR.md) 的密度直接相除，得到
\[
 \boxed{\quad
 4T_{\rm move}\le D(\mu'\Vert\mu)+D(\mu\Vert\mu')
            =B_\ell+B_d\le B_\ell
       \quad(2d+\delta\ge R).\quad}                               \tag{O2}
\]
首项用 \((a-b)\log(a/b)\ge2(a-b)^2/(a+b)\)。
此式只用两侧间隙的两片边缘，不收任何 \(J\)。
两带总宽可任意，只须满足括号中的条件。
某指定相在 \((0,(3/2-\alpha)/C_0)\) 有谱时，
[NEAR §2](NEAR.md) 的检测事件给 \(B_\ell\ge p_0^2\)。
特别对固定 \(\delta=1,\ \ell=C_0\log R+O(1)\)，
只要沿同一原提取有 \(\liminf_R\liminf_N B_\ell=0\)，
就有 \(\Delta_\xi\ge3/(2C_0)\)。
该读数的取样边缘在原圆，核比仍需真实转移，且对数没有统一幅界。

为识别两个换序，写 \(m=R-2\ell-\delta>0\)，
\(\omega_n,\omega_f\) 依次为 \(0,\ell,\ell+\delta\)
与 \(0,\ell,R-\ell-\delta\) 的有序三片律。
两者的第一、二片边缘都是 \(p_\ell\)，第一、三片边缘都是 \(p_{\ell+\delta}\)。
置 \(D_0(z,x,y)=\log u_\ell(z,y)-\log u_\ell(z,x)\)。
远片的两票比恒为 \(e^{D_0}\)，因为其中间核为 \(K_m\)，其余两核为
\(K_\ell,K_{\ell+\delta}\)。故有精确式
\[
 B_\ell=D(\omega_f\Vert\omega_f^\top)
       =E_{\omega_n}D_0,\qquad
 B_\ell^2\le T(\ell,\delta)\,E_{\omega_n}D_0^2 .                  \tag{O3}
\]
末式在近片的公平混合下用反对称性和 Cauchy。
例如，近片中这一对数差的真二矩一致有限就足以把 (O1) 的
\(T_N\) 下端提高到常数。即使没有二矩，一致可积与 \(T_N\to0\)
也足够，先截在 \(\pm M\)，得
\(B_\ell\le M\sqrt{T_N}+E_{\omega_n}(|D_0|\,{\bf1}_{|D_0|>M})\)。

## 2　只要求按起点平移以后的紧性

这部分可进一步免去对数尾的一致可积。让 \(\rho(dz)=K_R(z,z)\,dz/Z\)。
给定真实起始片 \(z\)，记 \(T_n(z),T_f(z)\) 为上述两种交换的条件后验平方。
给每个 \(z\) 任取可测区间 \(I_z\) 长度 \(L_z\)，令
\(\epsilon_z=p_\ell(\log u_\ell(z,x)\notin I_z\mid z)\)。
若 \(2\ell+3\delta\le R\)，则
\[
 \boxed{\qquad T_f(z)\le \epsilon_z+
      2(4+2\sqrt5)(1+L_z/2)\,T_n(z).\qquad}                         \tag{O4}
\]
为证此式，将 (94)–(96) 全部固定 \(z\)，把分母换为 \(K_R(z,z)\)。
其中 (94) 的交叉项在该点也与 \(\ell\) 无关，
因为反射卷积给
\((K_{R+\delta}-2K_R+K_{R-\delta})(z,z)\)，
倾斜时对三项分别乘 \(e^\theta,1,e^{-\theta}\)。
桥投影、调和核和 Cauchy 都在同一个 \(z\) 内完成。
所以对任意实 \(\theta\)，有 \(0\le V_\ell^\theta(z)\le(4+2\sqrt5)T_n(z)\)。
另一方面，令 \(f_x=\tanh((\log u_\ell(z,x)+\theta)/2)\)，
直接在远片律中交换 \(x,y\)，得到
\[
   V_\ell^\theta(z)=\int(1-f_x f_y)\,dT_f(z).
\]
这里 \(dT_f\) 是远片两票的三角判别被积测度，质量为 \(T_f(z)\)。
若两个对数都在区间同一侧的外部，其并集为交换不变事件，
所付质量至多原票的 \(\epsilon_z\)。
否则两数之间的闭线段与 \(I_z\) 相交。由至多 \(1+L_z/2\)
个半径一的闭区间覆盖 \(I_z\)，逐一取中心的负数为 \(\theta\)。
至少一项 \(1-f_xf_y\ge1-\tanh(1/2)>1/2\)，故有 (O4)。

因此若存在任意可测实平移 \(h_{R,N}(z)\) 使
\(\log u_\ell(z,x)-h_{R,N}(z)\) 在 \(p_\ell\) 下沿待检子列紧，
则 \(T(\ell,\delta)\to0\) 蕴含 \(T(\ell,R-2\ell-\delta)\to0\)。
先取固定大宽度，再积分 (O4) 并沿同一子列取极限。
用 [BRIDGE (Z1)](../physical-poweraudit94/BRIDGE.md)
和 [NEAR §2](NEAR.md) 的同一带内事件，得到与 (O2) 相同的支撑相结论。
固定步时可用 \(T_m\to0\) 代替 \(T_N\to0\)，对数紧性仍指原核真边缘。
这不要求 \(J\) 有界，也没有证明在真实提取上这样的中心必定存在。

## 3　再删一栏，只比较两个距离的两片律

记 \(p=p_\ell,\ q=p_{\ell+\delta}\)，二者的起点律同为 \(\rho\)。
用 \(I_z=[a_z,b_z]\) 如上，取
\[
 \varphi(z,x)=\operatorname{clip}_{[a_z-2,b_z+2]}\log u_\ell(z,x).
\]
在远片试验中，令 \(m_f=(\omega_f+\omega_f^\top)/2\)、
\(r_f=\tanh(D_0/2)\)。两数间的闭线段与 \(I_z\) 相交时，
\(\varphi(z,y)-\varphi(z,x)\) 与 \(r_f\) 同号，模至少
\(\min(2,|D_0|)\ge2|r_f|\)。其余点仍同号或为零。
因此在给定 \(z\) 下只将同侧外部两尾另计，有
\[
 \begin{split}
 T_f(z)&\le\epsilon_z+
    \tfrac12\int r_f(\varphi(z,y)-\varphi(z,x))\,dm_f(\cdot\mid z)\\
 &=\epsilon_z+\tfrac12\int\varphi(z,x)\,(q-p)(dx\mid z)\\
 &\le\epsilon_z+\tfrac12(L_z+4)\,{\rm TV}(q_z,p_z).
 \end{split}                                                     \tag{O5}
\]
这里 \({\rm TV}\) 取半个 \(L^1\) 距离。于是若上述条件平移紧，
只要 **两片** \({\rm TV}(q,p)\to0\) 即可使远片后验趋零。

即使没有紧性，也可取全体起点共用的区间
\[
 [a,b]=[-\log(Z(R-\delta)/Z(R))-k,\ 
                \log(Z(R+\delta)/Z(R))+k] ,
\]
其中 \(Z(t)=\operatorname{Tr}K_t\)。两个尾部同为交换不变事件，
高尾只收原票第一候选的 \(p\) 概率，低尾只收第二候选的 \(q\) 概率。
由 \(E_p u_\ell=Z(R+\delta)/Z(R)\)，
\(E_q u_\ell^{-1}=Z(R-\delta)/Z(R)\)，各至多 \(e^{-k}\)。
这给完全有限格的
\[
 \boxed{\qquad T(\ell,R-2\ell-\delta)
   \le 2e^{-k}+\tfrac12(J+2k+4)\,{\rm TV}(p_\ell,p_{\ell+\delta}).
 \qquad}                                                         \tag{O6}
\]
特别按 (O1) 证明中的检测事件和 [BRIDGE (Z1)](../physical-poweraudit94/BRIDGE.md)，
某指定相的低窗成立时，远片后验至少 \(p_0^2/8\)。
取固定足够大 \(k\)，则 \({\rm TV}(p_\ell,p_{\ell+\delta})\ge c/(1+R\delta)\)。

**两栏粗化。** 固定 \(\delta=1\)，只在 \(0,\ell\) 或 \(0,\ell+1\)
读 [COARSE](../physical-speed94/COARSE.md) 的两栏全带，
用公平符号选择位置，显示相对坐标。令 \(D_m\) 是这两个报告律的总变差。
在 (101) 改用 \(E|E[J\mid F]|\)，这正是总变差。
每次先增读的后验差的一范数不超过二范数，
故逐层两栏的损失不超过 \(2\sqrt{2\eta_j}\)。
由 (B9)，\(\sum_{j>m}\sqrt{\eta_j}\)
至多 \(\sum_{k>m}(k-m)3^{(k-m-1)/2}\sqrt{D_k^{\rm rec}}\)，
其中 \(D_k^{\rm rec}\) 是 (103) 的递推输入。
在 (111) 的停止层其乘 \(R\) 仍趋零。故
\[
 \liminf_R\liminf_N R D_m=0
       \quad\Longrightarrow\quad \inf_\xi\Delta_\xi\ge3/(2C_0).
\]
两栏合计 \(R^{3+o(1)}\) 个群元。若已有条件平移紧，\(R\) 因子可删去。
真实两栏上端尚未证明。
