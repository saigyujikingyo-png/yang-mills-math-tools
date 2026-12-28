# 全宽度同时降费的十五带原号判据

2026-12-17，EZ64–73。这里给一个只涉及**原片号**的充分条件，比 [EZ61](LIMITS.md) 少读局部网格。受 [NS5–7 的多带票数](../physical-nosplit170/CAPACITY.md) 启发。区别在于留出两条可任意改动的整个短带，并在逐列去权后先作一次台阶。这样能同时付最大的盒、所有小盒、逐场振幅和条件熵的零端。只取[分界引理 EZ1–16](BRIDGE.md) 及[核差分摊](TABLE.md)，不用 EZ27–57 的换形。

## 1　需测的唯一新增量

令 \(m=15,\ k=8\)。仍取 EZ17 的 \(w\) 与每段几何，把中心改成 \(t_h=(h-1)L/15\) 的最近整数，\(1\le h\le15\)。原 \(I_{hj}\) 在 \(t_h\pm w\) 用 B11 的同一个函数，\(\mathcal J,e_j,d_j,c_{hj}\) 按 EZ17 补到十五段。固定正间距，故 \(\sum_j e_j\le C/X,\ |\mathcal J^c|\le C\sqrt X\)。记
\[
 S_j^{\rm count}=\sum_{h=1}^{15} I_{hj},\qquad
 P_j^{\rm mid}=\rho(4\le S_j^{\rm count}\le11),\qquad
 \Delta_j=P_j^{\rm mid}+X^{-5/32}e_j,\qquad
 P^{\rm mid}=\sum_{j=1}^M P_j^{\rm mid}.
 \tag{EZ64}
\]
\(P_j^{\rm mid}\le d_j\)。每场至多三个号可进中档，因此也可直接测是否存在一个中档号。只读十五对完整空间片，或由真实 \(15\) 个两片核及相邻空隙在同一 Gauss 迹中对票数取系数。具体取 \(s=2w/L,\ H_j=W_s\circ{\bf1}_{a=j},\ \bar H_j=W_s-H_j\)，按时间次序作
\[
 E z^{S_j^{\rm count}}=
   X_{\rm cir}^{-1}\operatorname{Tr}
     \prod_h[(\bar H_j+zH_j)W_{(t_{h+1}-t_h)/L-s}],
 \qquad t_{16}=t_1+L .
 \tag{EZ65}
\]
没有把其余异号当成同一个原号。新增量无需读辅助扩散或新平台。

**结论。** 存在光滑、点规和全平移不变、正号闭支撑互斥的概率表。沿 EZ39 对 \(G_j,S_j,w_j,h_j=\sqrt{w_j}\) 的约定，在同一批 \(\mathcal J\) 有
\[
 \boxed{\begin{aligned}
 &\rho(S_j\setminus G_j)+\rho(\{A=j\}\setminus G_j)\le C e_j,\qquad
   \|{\cal D}h_j\|^2\le C\Delta_j/(L^2\log X),\\
 &\operatorname{osc}_D w_j^p\le C_p R/L,\qquad
   E_\rho(\operatorname{osc}_D w_j^p)^8\le C_p\Delta_j(R/L)^8
                           \quad(p>0),\\
 &d_D(w_j)+\|Q_D h_j\|^2\le C\Delta_j(R/L)^6,\qquad
                 D\subseteq D_R(x),\quad 1\le R\le L/16 .
 \end{aligned}}\tag{EZ66}
\]
第二行的振幅是给外部以后遍历整条真纤维的极差。没有分簇近似，没有对宽度作求并。

## 2　带有余量的多数票

只用正内源 \(J=I_{hj}\)。取 \(\eta=10^{-3}\) 的 EZ4，写 \(u_{hj}=K^\lambda(I_{hj})\)，置 \(B_{hj}=(u_{hj}-I_{hj})^2\)。EZ18 给
\(E B_{hj}\le C d_j/\epsilon\)，并且
\[
 E[B_{hj}\mid\text{段两端片}]\le C c_{hj}.
\]
后一式在 \(I_{hj}=1\) 直接，另一区域用 EZ5 和 \(a(p)\le p\)，给两端片后取均值。故按 EZ19 对任意三个不同带，
\[
 E_\rho B_{hj}B_{gj}B_{fj}\le C X^{-5/32} e_j\qquad(j\in\mathcal J).
 \tag{EZ67}
\]
现在固定原场，用十五个独立伯努利量、概率 \(u_h=u_{hj}\) 的多线性多数函数 \(F(u)=\Pr(\sum b_h\ge8)\)，只作数值映射。其偏导 \(F_h=\Pr(\sum_{g\ne h}b_g=7)\) 不读第 \(h\) 带。独立性只用于定义这个多项式，原场各带从未独立化。

给任何两个不同号 \(j,j'\) 及任意两份权，\(u_{hj}+u_{hj'}\le1+2\eta\)。因为两份平界参照由同一桥后验乘 \(a(p)\le p\) 后平均。由单调、逐变量 1-Lipschitz 及 \(F(1-u)=1-F(u)\)，两份 \(F\) 的和至多 \(1+30\eta\)。这条逐场不等式允许每列作不同有限凸组合，再取 \(2/3\) 以上的支撑门槛。

在 \(I_{hj}=1\) 上，若 \(S_j^{\rm count}\le3\) 或 \(\ge12\)，其余十四份达到七票要求至少三个伯努利结果与相应真号不同。用条件独立伯努利试算、三元组求并、再用有限和的平方界及 EZ67，得
\[
           E_\rho I_{hj}F_h^2\le C\Delta_j .
 \tag{EZ68}
\]
本带导数按 \(F_h^2\) 作外权。网盒最多只读一带，改动时 \(F\) 对该带是仿射的，同一外权也付方差。用 EZ4 知 EZ22 中费用上端可改为 \(C\Delta_j\)。误差 \(E|F-I_j|^2\le C e_j\)，因源与多数目标不齐按 \(d_j\) 收，全齐时错误至少三份，按 EZ67 收。振幅仍 \(\le CR/L\)。按 EZ23 前的逐列有限凸组合去掉 \(\lambda\)，记输出 \(Z_j\)，保留刚才的费用及互斥余量。

## 3　任意重置两带也不能轻易过平台

若只许改 \(D_{\lfloor L/16\rfloor}(x)\) 的原边，最多两处带的全部读数受到影响，因为
\[
              L/8+8w+O(1)<2L/15 .
\]
若 \(S_j^{\rm count}(U)\le3\)，任意重置两带的伯努利参数后，多数过线至少还要三份未动带误报。若 \(S_j^{\rm count}(U)\ge12\)，最多两带任意重置后，多数未过线也要至少三份未动带漏报。因此在这两端事件上，同时对所有这样的 \(U'\)，单候选满足
\[
 \left|F(u(U'))-{\bf1}_{S_j^{\rm count}(U)\ge12}\right|
  \le T_j^\lambda(U)
       :=\sum_{h<g<f}\prod_{a\in\{h,g,f\}} |u_{aj}(U)-I_{aj}(U)|,
       \qquad E_\rho(T_j^\lambda)^2\le C X^{-5/32}e_j .
 \tag{EZ69}
\]
三个误判不必与被改动位置预先绑定。对 \(Z_j\) 用同样凸组合的 \(T_j^\lambda\) 做上界，不乘候选数。令 \(\zeta\) 从 \(2/3\) 到 \(3/4\) 光滑升阶。除中档与凸组合的 \(T>1/8\) 外，\(\zeta(Z_j)\) 在每个最大允许纤维上恒为对应端点。总例外概率至多 \(C\Delta_j\)。这一步发生在全平移平均之前，不要求不同平移投票逐场相同。

令 \(V_j=\zeta(Z_j)\)。\(\sum V_j\le1\)，且 \(E|V_j-I_j|^2\le C e_j\)。对每个允许盒和任意 \(p=2,8\)，有
\[
             E_\rho(\operatorname{osc}_D V_j)^p
                        \le C\Delta_j (R/L)^p .
 \tag{EZ70}
\]
EZ69 给例外率，EZ4 给逐场振幅。型域平滑化用 EZ23 的乘积球核。这次要保 EZ70，取一致逼近误差至多 \(\min_{j\in\mathcal J}\Delta_j/L\)，并同时保持所有型能上端的固定倍数。该最小值严格正。每份后验先在固定几何和内热时上由高斯积分给出连续函数，积分用有界支配，有限次中位数与组合保连续；紧场上可作所需一致逼近。逐场振幅仍用同步扰动。再全平移平均，EZ70、梯度和误差上端由 Jensen 保持。

对小盒方差按 EZ24 的网覆盖用 \(\Delta_j\)，\(R>w/8192\) 的方差用 EZ70 的 \(p=2\) 式，因 \(R/L\) 已有固定正下端。最后对平均后的每列用 EZ39 的末台阶并补零号，支撑和误差如前。按 FO17，条件熵由方差及 EZ70 的 \(p=8\) 式给出，得 EZ66。整个证明没有要求大盒只碰到一带，也没有把平移平均造成的票差当作 \(\Delta_j\)。

## 4　若中档少一份对数

设
\[
        b_X=X P^{\rm mid}+X^{-5/32}.
\]
该量无条件有界。由 EZ17 与 EZ64，同时去掉 \(e_j>C_\omega X^{-2}\) 或 \(\Delta_j>C_\omega b_X X^{-2}\) 的号，至多丢预定比例 \(\omega\)。沿 [EZ40](BOX.md) 的归一，此同批正号保留支撑、真起点和全局熵，另有
\[
 \boxed{\quad
 \beta^{-1}E|\nabla\sqrt{f_j}|^2\le
             \frac{C_\omega b_X}{XL^2\log X},\qquad
 d_D(f_j)+\|Q_D\sqrt{f_j}\|^2\le
             \frac{C_\omega b_X}{X}(R/L)^6 .
 \quad}\tag{EZ71}
\]
故只需真实中档率 \(P^{\rm mid}\le C/(X\log X)\)，就能在**原逐场振幅**下把全部宽度统一多除 \(\log X\)，Fisher 则多除 \((\log X)^2\)。若只知 \(P^{\rm mid}=o(1/X)\)，也已有全部宽度的统一严格降阶。该中档率是新增的有限阶检查，未从普通 S1 推出。无此小量时，[EZ50](GROW.md) 仍给到 \(c_0\beta^{1/4}\) 的对数上端。


## 5　余项可取任意固定负幂，且可接增长盒宽

取任意预先固定的整数 \(a_0\ge2\)，改用
\[
 m=8a_0-1,\quad k=4a_0,\quad r_*=2a_0-1,\quad
 \sigma=\frac{7r_*}{32}-\frac12,\quad
 P_j^{\rm mid}=\rho(a_0+2\le S_j^{\rm count}\le m-a_0-2).
 \tag{EZ72}
\]
取 \(w=\max\{64^b:64^b\le L/(1024a_0),\,b\in\mathbb N\}\)，等距取整的 \(m\) 条带，EZ4 的 \(\eta\le1/(100m)\)。\(a_0=2\) 正是上文的十五带，参照误差允许取更小。即使把 \(L/16\) 增加任一固定倍数的 \(\beta^{1/4}\)，仍有
\[
 L/8+8w+O(\beta^{1/4}+1)<a_0 L/m
\]
在同史充分细格成立。故最多可改 \(a_0\) 带。在真票不超过 \(a_0+1\) 时，损坏后到 \(k\) 至少还差 \(r_*\) 票。高端用补票同理。对一带偏导，另 \(m-1\) 带恰有 \(k-1\) 票且本带为一时，任一末端也至少有 \(r_*\) 处误判。把 EZ67、69 的三元组换为 \(r_*\) 元组，由相同的 HS 真迹有
\[
 \frac C X(Xe_j/\epsilon)^{r_*/2}
 \le C e_j X^{-\sigma}\qquad (e_j\le X^{-3/2}).
\]
其它步骤逐字用 \(X^{-\sigma}\) 代 \(X^{-5/32}\)。故 EZ66、71 对应成立，误判余项的负幂可预先取到任意大。每次改变 \(a_0\) 都须以本次的原票数重新检查中档概率，常数可依赖 \(a_0\)。

最后，令全平移平均后的光滑 \(V_j\) 暂不过末台阶，直接作为 [EZ50](GROW.md) 的输入 \(z_j\)。几何、优化和重抽核各列共用的步骤照旧，去权仍逐号。取 \(e=\Delta_j,\ b_X=XP^{\rm mid}+X^{-\sigma}\)。EZ70 已给出扩大到 \(L/16+C_*q\) 的八次振幅，故五次换形同步远块后，所有宽度直接用 FO17，不需大盒端点恒定。EZ30 只用 \(\Delta_j\ge X^{-2-\sigma}\) 和先固定指数再加细的限序。支撑误差仍用 \(e_j\)。于是同一批式 EZ71 可选另一张表，使
\[
 \boxed{\ \ d_D(f_j)+\|Q_D\sqrt{f_j}\|^2\le
 \frac{C_\omega b_X}{X}(R/L)^6
  \left({\bf1}_{R\le q}/\log X+{\bf1}_{R>q}\right),\qquad
 \beta^{-1}{\cal F}(f_j)+\sum_e d_e(f_j)
             \le\frac{C_\omega b_X}{X L^2\log X} .\ \ }\tag{EZ73}
\]
此时逐场振幅取 \(C_p(R+q)/L\)，EZ57 右端也乘 \(b_X\)。固定 \(q\) 时恢复 \(C_{p,q}R/L\)。只取 EZ71 的表不经换形，对全部宽度一直有 \(C_pR/L\)。若要同时登记四带与多带表的原列，先取各次 EZ17 的 \(e_j\) 之和筛选，仍只去 \(O(\sqrt X)\) 列。
