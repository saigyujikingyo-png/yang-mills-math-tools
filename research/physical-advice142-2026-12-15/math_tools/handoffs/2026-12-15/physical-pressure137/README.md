# 第 137 轮　真实压强减法、64 张中心扭迹与热秩尺度的动量检验

2026 年 12 月 16 日。固定 [第 136 轮 H1](../physical-hodge136/README.md) 的同一条基本表示 \(SU(2)\) Wilson 历史、完整 Gauss 迹、实矩形、正整数重数、共同四体积减法以及真实格平移。中心扭曲取 [G6–8](../physical-group120/README.md) 的平坦截面及磁片。任何有限组长度、时长、分母、物理层、原格对齐和精度，先按同一原限序加细、扩外盒。在所得表上才放开层号、长宽比和测试参数。可给同一普通表保留相容的扭迹子列，不要求扭迹极限唯一。符号 \(\lesssim\) 的常数允许依赖原运行和指定固定参数。

**主要结果。**

* 只在[普通 S1 全尾](../physical-spectra116/RECORDS.md) \(X_nJ_n=O(1)\) 下，用分母 2、4 作同一换轴，将 [G10](../physical-group120/README.md) 所需的电迹一次系数控制到 \(O(1)\)。因而 G2 和 G17 在所有固定正紧形状上的加性误差都可取常数。这里不加小首指数、带电重数有界或局部可读号条件。
* 再按 H1 取反设列。记 \(C=C_G\)，\(Y_0,Y_\parallel,Y_\perp\) 如 H50。真实的磁正谱给出
\[
 \boxed{\quad Y_0\ \ge\ Y_\parallel\ \ge\ Y_\perp\ \ge0,\qquad
 Y_0\ge C/8,\qquad Y_0+3Y_\perp\ge C/2 .\quad}                    \tag{PE1}
\]
  第一项是中性，第二项只有短轴带电，末项是其余六种的每一种。H65 的 \(3/7\) 取等表不能扩成这种真实磁迹。三根长边的七个非零电扇区在正能窗上同值，适用 H1 的任意相对速率。下面也给出两类非空磁图、满秩图、奇偶分母和能窗的联合限制。
* H42 的两侧重数下端同时适用于**全电中性**的普通副本。只要三长边的带电极限非零，同样的两侧下端还适用于短轴带电、两根长轴中性的那一种电角色。压强保留当层当盒的真实首指数。新限制仍容许 P1b 的形式谱型。
* 对同盒压强有 \(Q/a(\tau)\le\tau(x^{-2}+y^{-2})\)。代回真实配对可把普通 H41 的截点从 \(O(r^2a(\tau))\) 减到 \(O((1+\log r)^2a(\tau))\)，仍保留 \(O(r^{-4})\) 的平方和尾界。§7 在时长 \(s/(xy\,a(\tau))\) 保留全部指数读数及正热谱。§9 按同一热秩预算以 \(C+24K\) 作压强检验，\(K\) 是 PE17 中一份非负磁投影。
* **PE58** 允许 \(Txy\) 达到 \(O(1/\lambda)\)，其中 \(\lambda\) 上控较小参考方盒的同层首指数除面积。三条长边只需分别比该参考边长大无穷倍，不要求彼此可比。用 PE63 的三次余项逐根比较，去除了 \(h_m\lambda^2\) 的上端假设。若稍短边的三向无限压强均为 \(o(\lambda)\)，PE65 只剩精确的二次函数。
* **PE81–85** 检验 [第 115 轮 P40](../physical-pressure115/README.md) 的三次幂取等。若有 §10.11 的条件或替代条件 PE86，则实际移动盒的同一份三维联合谱必须在 \(507<skE^3<535\) 中含有 \(\gtrsim h_m\) 份 \(|\mathbf p|^2>1.01E^2\) 的副本。PE88 允许直接取 \(X_1=X_2=X_3=h_m^{1/6}\)、\(s=1\)。用斜正谱的真实配对证明二阶位移等式。四阶位移若也取径向候选值则矛盾。固定盒的 [K42](../physical-cone110/EUCLIDEAN.md) 还不能直接排除这里的移动盒副本。

**阅读顺序。** §1 只用普通 S1 全尾。§§2–7、9.1–9.2 和 10.4–10.8 取 H1 反设，另在各处写明尺度范围。§8 单列附加位移公式的检验。§9.3 起的支撑结论要压强曲线上端。§10.9–10.17 先取 PE66，三次幂取等从 §10.11 加入。§10.18 用两向无限条件另给普通谱的入口，§10.19 可直接取标准立方盒，§10.20 给出 PE89 的有限热迹检验。§11 的反向表只验所列条件。§12 列物理对照。§13 列复算与未解项。P1b 尚未封闭。

## 1　先在普通全尾消去电缝的一次项

### 1.1　两个分母固定两个空间

沿用 [G3](../physical-group120/README.md) 的 \(h_n=X_n+O(1)\)，\(|h_{n+1}-h_n|\lesssim1\)，单位 \(u_n=2^nu_0\)。写 \(F_{n,e}(T;S)=Z_{[e]}(T;S)\)，静态磁图为零，\(e\) 是三位电插入。定义
\[
 D_{n,e}(S)=F_{n,e}(2;S)-F_{n,e}(1;S).
\]
在任一固定正紧形状窗，取略大窗包含所用节点。以普通谱 \(v=w-a_n(S)\) 上的 \(\sum v^2e^{-Tv}=O(1)\) 控制 \(|F''_{n,e}|\)。因此有
\[
 F_{n,e}(T;S)=F_{n,e}(1;S)+(T-1)D_{n,e}(S)+O(1).                 \tag{PE2}
\]
删任一有理时间平移只费两倍普通非零动量热权，也是 \(O(1)\)。

在 [H46](../physical-hodge136/README.md) 取 \(a=l=1,\ j=b=c=0,\ T=x'/q,\ q=2,4\)。变基为 \(\widetilde T=T_0,\ \widetilde X=qT_0-X\)，其余两列不动。新时间长 \(x/q\)，新空间为 \((x',y,z)\)，模二基变换是恒等。每个 \(q\) 的两端各删一道平移，得
\[
 F_{n,e}(x'/q;x,y,z)=F_{n,e}(x/q;x',y,z)+O(1).
\]
减掉另一分母下的同式后，空间各自固定，PE2 给
\[
        x'D_{n,e}(x,y,z)=xD_{n,e}(x',y,z)+O(1).
\]
另两轴同样成立。故对 \(\delta_{n,e}=D_{n,e}(1,1,1)\)，
\[
 D_{n,e}(S)=\operatorname{vol}(S)\delta_{n,e}+O(1),\qquad
 \delta_{n+1,e}=2D_{n,e}(2,2,2)+O(1)=16\delta_{n,e}+O(1).         \tag{PE3}
\]
中式用 \(F_{n+1,e}(T;S)=F_{n,e}(2T;2S)\)，共同减法和同一历史至关重要。由普通迹及 \(h_{n+k}\le h_n+Ck\)，
\[
 |\delta_{n,e}|\le 16^{-k}O(h_n+k+1)+C\sum_{j=1}^k16^{-j}.
\]
先取每个固定 \(k\) 所需的物理前缀，再送 \(k\to\infty\)。从而 \(\delta_{n,e}=O(1)\)。取限只用有限原格上的每个固定前缀。

由 PE2 和单个分母的等式，普通电缝在所有固定紧形状间只差常数。再在 H46 取 \(q=2,\ a=l=1\)，让 \(b,c\) 各取 0 或 1，可将任一位加到另一位。三个位置上作这些操作，七个非零 \(e\) 同轨。故所有单边及普通非空电缝同值到 \(O(1)\)。这也给出 G10 的 \(c(y,z)=O(1)\)。整个 §1.1 只用了普通谱的曲率与非零平移热权，没有依赖 H1 的移动窗估计。

### 1.2　把常数误差送到 64 张表

令 \(\eta\) 为四个生成圈上的二元交错型，\(\rho=\operatorname{rank}\eta=0,2,4\)。取 \(H_{0,n}=h_n\)，\(H_{2,n},H_{4,n}\) 为单位四方体上一条边、两条互不相交的边的扭迹。则
\[
 \boxed{\quad Z_{n,\eta}(\ell)=H_{\rho,n}+O_K(1),\qquad
          |H_{\rho,n+1}-H_{\rho,n}|\lesssim1 .\quad}             \tag{PE4}
\]
具体地，单条静态磁边的无插入正迹已为 \(H_{2,n}+O_K(1)\)。[G7 及 G16](../physical-group120/README.md) 允许用其二阶差支付加一行及相应一列的费用。先得两边星与三角形，再得三点上任一非空静态图。删去时间后静态图 \(\mu\ne0\) 时，同秩二的电向量恰在 \(\operatorname{row}\mu\) 内，故所有秩二图已覆盖。满秩图之间按交错型合同变换比较。满秩图在每个方向的二阶导均由相应静态正迹的二阶差上控。按 G16 后的十六节点插值，非空单项 \(I\) 的系数满足 \(d_{n+1,I}=2^{|I|}d_{n,I}+O(1)\) 且 \(d_{n+k,I}=O_K(h_n+k+1)\)。同 PE3 的逆推消去这些系数。最后换层即得第二式。

作电 Fourier 反演。记 \(\mathbf m=(\mu_{23},\mu_{31},\mu_{12})\)，\(\alpha\) 为电角色，\(\Phi_{\mathbf m,\alpha}\) 为正投影热迹。固定紧形状上一致有 \(\Phi_{\mathbf m,\alpha}=N_{\mathbf m,\alpha}+O_K(1)\)，其中
\[
\begin{array}{c|c|c}
  \mathbf m & \alpha & N_{\mathbf m,\alpha}\\ \hline
 0&0&(h_n+7H_{2,n})/8\\
 0&\ne0&(h_n-H_{2,n})/8\\
 \ne0&0&(H_{2,n}+H_{4,n})/2\\
 \ne0&\mathbf m&(H_{2,n}-H_{4,n})/2\\
 \ne0&\notin\{0,\mathbf m\}&0
\end{array}                                                       \tag{PE5}
\]
因为 \(\mathbf m\ne0\) 时，满秩等价于 \(\mathbf m\cdot e=1\)。取固定正小窗 \(|v|\le d\)，每个扇区的实际计数为 \(N_{\mathbf m,\alpha}+O_{K,d}(1)\)，窗内 \(\sum v=O_{K,d}(1)\)。证明用 \(\Phi'\) 的割线界与 \(\Phi''\) 的中心二阶差界。窗外的热权与带一次幂的热权均由二阶和支付，窗内的一次幂误差用二阶和支付。此处也可取只有上端 \(v\le d\)，负端用 \(v\ge-a_n(S)\)。因此 [G23a、G23b](../physical-group120/README.md) 与[第 130 轮的计数讨论](../physical-cuts130/README.md) 中，普通未校正电热权也能达到常数误差。

## 2　审计 H7 和 H40 的归一

下文改用 H1 的层号 \(m\)，粗体 \(\mathbf m\) 仍专指磁图。加上无严格有限初值和一列 \(X_n\to\infty,\ c_n\to0\) 的反设。取
\[
 \epsilon=c_n+X_n^{-1},\quad
 R_n=\left\lfloor\log(1/\epsilon)/(2\log16)\right\rfloor,\quad
 m=n+j,\quad R_n/2\le j\le R_n .
\]
依 [H1、H7–H9、H15–16](../physical-hodge136/README.md) 与 [T6–9、T25](../physical-torus135/README.md) 共同提取普通带标记聚点 \(G\) 和固定层移。基本活动边乘积上限用 \(\epsilon^{-1/10^8}\)，辅助盒的四体积至多 \(\epsilon^{-1/10^7}\)。固定边均有正下端。每条实际谱指数按迹 \(e^{-Tv}\) 计，普通 \(a_m(S)\) 是 \(-v\) 的最大值。静态磁谱同样记 \(v\)，其 \(-v\le a_m(S)\) 由 [G6](../physical-group120/README.md) 在任意长时间取首指数得到，允许磁正迹为空。

### 2.1　有电或磁插入时的逐轴上端

设 \(P_4\) 为四体积。对每张 \(\eta\) 及每个时间方向 \(T\) 有
\[
 |Z_{m,\eta}-H_{\rho,m}|+
       \sum_{i\ {\rm static}\ \mu}(Tv_i)^2e^{-Tv_i}
                  \lesssim P_4^2 .                               \tag{PE6}
\]
第二项用删去该时间行后的**无电插入**正迹。起点是 PE4。归纳伸长一根轴，先固定其余各边。把该轴改读为时间，在固定长度 \(t_0/2,t_0,3t_0/2\) 上用已经得到的上端。静态正迹的中心二阶差逐根上控 \(t_0^2\sum v_i^2e^{-t_0v_i}\) 的固定倍数。电插入的二阶导绝对值也受此正和控制，取稍宽起始窗，用割线减去二阶余项可控制带插入的一阶导。长到 \(T\) 时二阶导上端只增因子 \(e^{(T-t_0)a_m(S)}\)，由 T6 至多 \(e^{O(P_4\epsilon^{0.48})}\)。积分两次恰付 \(O((T/t_0)^2)\) 倍。重复至多四轴即得第一项，最后任取时间用其固定倍率邻点再得第二项。普通 H7 的前两项为特例。非零动量项用下节的四阶差界即可。

### 2.2　同一平方和随第三边增长

固定 \(z>0\)，两根长边 \(x,y\) 的面积为 \(V=xy\)，三根都长时用 \(V=xyz\)。取 \(I=\{w_i\le V^{-6}\}\)。普通 H40 可由无缝 H19、H7、H9、H15–16 独立读出。固定 \(T\) 时小窗展开到二次，除以 \(V^2\) 的余项为 \(o(1)\)，因为 \(\sup_I|v_i|\to0\) 且 PE6 控制平方和。计数只差 \(O(\log V)\)。在 \(T=1\) 先界一次系数，再任取两个系数的聚点。固定大 \(T\) 时高端归一热权在层上极限中至多 \(O_z(T^{-29/10})\) 或 \(O(T^{-6})\)，而无缝极限分别为 \(T^2C_G(z)+o_{T\to\infty}(1)\)、\(C_G(T)\)。令 \(T\to\infty\)，两项多项式的系数唯一，得
\[
 V^{-2}\sum_I v_i\to0,\qquad
 V^{-2}\sum_I v_i^2\to
 \begin{cases}2C_G(z),&V=xy,\\0,&V=xyz.\end{cases}              \tag{PE7}
\]
这里 \(C_G(t)\asymp t^{-6}\) 使用 [W17](../../2026-12-14/physical-winding108/README.md) 及 H1 的层移版本。

两种读数可以直接对接。令 \(1\ll z\le\min(x,y)\)，\(D=2^{\lfloor\log_2 z\rfloor}\)。以 \(m+\log_2D\) 为单位，空间为 \(x/D,y/D,z/D\)，谱指数为 \(Dv_i\)。PE6 在单位时间给
\[
        \sum_{w_i\le(xyz)^{-6}}\!\!\!\!\!\!(v_i/(xy))^2
                                  \lesssim D^{-6}.               \tag{PE8}
\]
因 \(D|v_i|=o(1)\) 于该窗，右端由 \((xy/D^2)^2/(Dxy)^2\) 得到。三维的原分母再多 \(z^2\)。若 \(z=D\) 且 \(x/D,y/D\to\infty\)，在新层提取 \(G'\)，用两长边 PE7 得到左端乘 \(D^6\) 后趋于 \(2C_{G'}(1)\)。核对截点时，新层原小窗端为 \((xy/D^2)^{-6}\)，旧窗端乘 \(D\) 为 \(D^{-17}(xy/D^2)^{-6}\)。在两窗间逐倍频档数，H9 对 \(s\) 档以 \(H\asymp s^{-1/6}\) 给 \(O(1+|\log s|)\) 份，平方费用相加为 \(O((xy/D^2)^{-12}(1+\log(xy/D^2)))\)。所需 \(H\) 在辅助余量内。两长边的正数与三长边的零因而相容，不能用这两个极限单独反证。

## 3　任意长宽比的三长边扭迹

下文三个长圈为 \(T,X,Y\)，长度 \(T,x,y\)。短圈记 \(Z\)，长度 \(z>0\) 固定。设 \(P=Txy,\ \sigma=\min(T,x,y)\to\infty,\ P\le\epsilon^{-1/10^8}\)。证明中有限个固定倍长，或两、三次拼接的临时乘积可在 H7–H16 的辅助余量内使用。取 H50–H52 的共同提取，写
\[
 \begin{split}
 C(z)&=Y_0(z)+Y_\parallel(z)+6Y_\perp(z)=C_G(z),\\
 A(z)&=Y_0(z)+Y_\parallel(z)-2Y_\perp(z)=C(z)-8Y_\perp(z),\\
 B(z)&=Y_0(z)-Y_\parallel(z)=C(z)-2R(z),\qquad
 R=Y_\parallel+3Y_\perp .
 \end{split}                                                       \tag{PE9}
\]
此处 \(A,B\) 是三长边的极限函数，与 PE4 的常数 \(H_{\rho,m}\) 分开使用。本节证明存在同一子列上的 \(D(z)\)，使任意上述速率都给
\[
 \boxed{\qquad
  Z_{m,\eta}(T,x,y,z)=H_{\rho,m}+P^2 K_\eta(z)+o(P^2),\qquad
  K_\eta=
   \begin{cases}
     C,&\rho=0,\\
     A,&\rho=2,\ \eta Z=0,\\
     B,&\rho=2,\ \eta Z\ne0,\\
     D,&\rho=4 .
   \end{cases}
 \qquad}                                                         \tag{PE10}
\]
\(\eta Z=0\) 表示短圈在交错型的根空间中，等价于它没有接边。PE10 中三条长边的相对速率可任意变化。除以 \(P^2\) 前，常数项必须按秩分别扣。

### 3.1　先读一条边

以长圈 \(T\) 作普通时间，空间 \((x,y,z)\)，\(I\) 为两长边小窗。在每个电扇区有
\[
       \left|\sum_{I,\alpha}v_i\right|\lesssim_z (xy)^2 .
\]
确实在时间一用 PE6 及稍宽时间窗的割线控制投影迹的一阶导。高端 \(v>1\) 用二阶和，窗外 \(0<v\le1\) 用 H15 在固定时间的上端，改用 \(w\) 截点时 H9 给同样的余量。小窗中删 \(e^{-v_i}\) 只用二阶和。由 H45 与 PE5，\(N_{[e]}=H_{\rho,m}+O(\log(xy))\)。因此在 H48 的二次展开中，零次和一次项扣常数后除 \(P^2\) 只费 \(O(\log(xy)/P^2+1/T)\)。H47 保证二次系数与参考方盒同值到 \(o(1)\)。亦可直接在这一展开的两端用 H46 的 \(q=2,\ T=x'/2\)，逐轴将两盒接到共同较小盒，不必先知道一次系数比 \(O(xy)\) 更小。

核对 H47–H49 的较精确版本时，先在 \(H^{-6}\) 截点展开，\(H\asymp P\)。H15 支付高端，二阶 Taylor 余项由 H7 乘 \(O(T H^{-6})\) 支付。将系数换到 \((xy)^{-6}\) 截点，按 H9 在中间各倍频档计数，三项代价不超过
\(O(\log P),\ O(P(xy)^{-7}\log(xy)),\ O(P^2(xy)^{-14}\log(xy))\)。
它们均为 \(O(P^2\sigma^{-49/10})\)。H46 在 \(q=2,4,6\) 对应三个固定节点，二次插值不改变误差幂。方盒未除面积的二阶和多乘 \(L^4\)，所以 H49 的幂确为 \(-9/10\)。这里 \(P\) 可大于单个空间小窗允许直接作二阶 Taylor 的时长。

对电插入作三位反演，非空电缝若只连长圈，就给 \(Y_0+Y_\parallel-2Y_\perp\)。若连短圈就给 \(Y_0-Y_\parallel\)。无插入给 \(C\)。任一单边图至少有一个长端点，将它作为普通时间，得到 PE10 的单边版本。特别两根长轴组成的静态磁边，以第三根长轴作时间时二阶差非负，给 \(A\ge0\)。长短各一端的静态磁边同理给 \(B\ge0\)。仅此一步已得 \(Y_0\ge C/8\)，因为
\[
   Y_0=(C+3A+4B)/8,\quad Y_\parallel=(C+3A-4B)/8,\quad
   Y_\perp=(C-A)/8 .                                              \tag{PE11}
\]
这一步实际上只需 H45–H48。即便不用 PE4，也可在三根长边可比时直接以 H47 比较旁轴变长前后的 \(L_{[e]}\)，在磁时间的二阶差中把公共一次项消掉。

### 3.2　磁补偿平移的四阶差费用

以下给出 [W46](../../2026-12-14/physical-winding108/RESIDUES.md) 在静态磁图上的用法。记 \(M_\mu(s)\) 为无电插入的磁正迹，\(V_b(r)\) 为沿空间 \(b\) 移动 \(r\) 圈的补偿平移。取有理 \(r\)，首指数 \(a\) 用普通空间的上端。若 \(sa\le1/2\)，有
\[
 \begin{split}
 \big|\operatorname{Tr}U_e (I-V_b(r))e^{-sH_\mu}\big|
 &\le2\operatorname{Tr}1_{\{V_b(r)\ne1\}}e^{-sH_\mu}\\
 &\le C\sum_{k=0}^4(-1)^k{4\choose k}M_\mu((k+1)s).
 \end{split}                                                       \tag{PE12}
\]
\(H_\mu\) 在此表示以 \(v_i\) 为本征值的共同减法后生成元。任意有限个这样的平移可逐个删除，左边还可带其余对易酉算子。

**补偿核的核对。** 按 [G7](../physical-group120/README.md) 与 [MSEAM §§3–4](../../2026-12-13/physical-twist88/MSEAM.md)，令 \(c_b(k)=\ell_b(k+1)-\ell_b(k)\) 为单步跨截口次数，\(\ell_b(k)=\lfloor k/N_b\rfloor\)，\(g_b(k)=\ell_b(k+p)-\ell_b(k)\)，\(p=rN_b\) 为整数。沿 \(b\) 移 \(p\) 步，同时在 \(j\)-边上加模二中心符号
\(\mu_{bj}g_b(k_b)c_j(k_j)\)。因 \(g_b(k+1)-g_b(k)=c_b(k+p)-c_b(k)\)，磁面不变。组合律按跨口次数望远镜相消，\(V_b(1)=U_{\mu(b)}\) 且 \(V_b(2)=1\)。两方向补偿的交换差为顶点函数 \(\mu_{bj}g_b g_j\) 的上边缘，在 Gauss 空间为恒等。全部补偿与平坦电插入对易。对同一组有限分母可先用一个更细的共同格。多方向的斜时间圈按逐轴移动的路径闭合。它与空间 \(j\) 圈所张二链上的薄片贡献 \(\sum_b\mu_{bj}g_b\) 正由闭合中 \(j\) 截口的补偿抵消，余下的二周期为指定的 \(e_j\)。改变空间路径的顺序只差上述顶点规变。多加一整圈正对应将该空间行加到时间行并同步加列。

**为什么能用四阶差。** 固定物理层和所有实际长度。磁正迹由普通迹上控，每个有界窗只有有限个实际副本。对一个方向同时保留 \(\mathbb Q/2\mathbb Z\) 平移，按有限簇取相容子列。该群可除，故角色群无挠。对磁谱非空的情形，以自身最低 \(v_*\) 写 \(w_i^\mu=v_i-v_*\ge0\)，只在本段计数时使用它。若 \(N(u)\) 数 \(w_i^\mu\le u\) 的非平凡角色副本，[点乘增秩 A1–A3](../../2026-12-14/physical-flataudit103/PRODUCT.md) 给 \(N(16u)\ge5N(u)/4\)。理由是有限低窗的角色及其和、差可在同一有限网格分清。取正半边 \(r_0=N(u)/2\) 份正交函数，以 \(f_i f_j/(\sum_l|f_l|^2)^{1/2}\) 作试向量。磁核逐点非负，补偿为保测换元，故 Bessel 收缩、总费用 \(4ur_0\) 和原正半边重叠至多 \(r_0/2\) 的估计照用。端点先避开有限谱簇再从上方逼近。此论证只在原格乘函数。空谱时 PE12 自动成立。

于是 \(s w_i^\mu<1\) 的非平凡角色热权由 \(1\le s w_i^\mu\le16\) 一带乘固定常数控制。对 \(s w_i^\mu\ge1\) 有 \(s v_i\ge1-sa\ge1/2\)，故每份可用 \(C e^{-sv_i}(1-e^{-sv_i})^4\) 支付。相加即 PE12。右端用的始终是共同减法，未把磁首指数当成普通首指数。取 \(r=1\) 即可在磁时间上为一次交错型初等操作付费。

### 3.3　秩二图的传递

先固定一个长时间，删去它后剩两长一短。任一非空三点静态图若不接短圈，已经是一条边。若接短圈，重标为 \(XZ\) 先存在，另两条可能的边为 \(YX,YZ\)。以 \(Y\) 为时间，静态正迹只有 \(XZ\)。将 \(X,Z\) 的任意行加到 \(Y\) 行，可独立补足另两条边。PE12 右端在该正迹上是 \(o(P^2)\)，因为 PE10 单边式的常数项和 \(P^2\) 项均被四阶差消掉。故全部三点静态图已有 PE10。

任一秩二四点图可选一根长时间使余图非空。电插入属于其余图行空间，PE12 允许全部删去，费用仍为 \(o(P^2)\)。以长行作目标的初等操作固定短生成圈，故 \(\eta Z=0\) 与否始终不变。这完成秩二情形。纯电图即使在短时间下有多条边也已覆盖。

**已经得到的更强序。** 在短时间 \(z\) 取静态图 \(XY\)，再插入沿 \(X\) 的电缝。原图无短边，插入后秩二且有短边。两迹之差是负电符号正投影的两倍，常数 \(H_{2,m}\) 消掉。按 PE10 除 \(P^2\)，得
\[
              A-B=2(Y_\parallel-Y_\perp)\ge0.                    \tag{PE13}
\]
结合 PE11，PE1 全部成立。此处短时间只用一次电投影正性，未要求短时间删平移免费。

### 3.4　满秩只有一个系数

满秩图以任意长轴作时间都留下非空静态图。由 PE12，每次以长轴为目标的同步加行列只费 \(o(P^2)\)。取与短圈配对为一的长圈 \(X\)，以它消去另外两根长圈与短圈的配对，再将短圈加到另两根长圈，消去它们与 \(X\) 的配对。剩余两长圈的配对必为一。长圈间置换由三次初等加法实现。于是全部满秩图在同一盒上只差 \(o(P^2)\)。

要比较不同盒，仍需证明二次系数的存在。固定 \(x,y,z\)，\(W=xy\)。满秩迹记 \(F(s)\)，去掉电插入的静态正迹记 \(M(s)\)。每个移动 \(s\to\infty\) 且 \(sW\) 在所用范围内，秩二结果给
\[
  [M(s)-H_{2,m}]/(sW)^2=K(z)+o(1),\qquad K=A\ \text{或}\ B .
\]
\(e^{-as}M''(s)\) 非增，\(a=a_m(x,y,z)\)。在 \([s/2,s]\) 与 \([s,3s/2]\) 上各取步长 \(s/4\) 的二阶差除以步长平方。它们是 \(M''\) 在两段上质量一的三角平均，均为 \((2K+o(1))W^2\)。因 \(as=o(1)\)，两边夹得 \(M''(s)/W^2=2K+o(1)\)。对 \(s_0\le s\) 有
\[
 |F''(s)-F''(s_0)|
    \le |M''(s)-M''(s_0)|+
          2(e^{a(s-s_0)}-1)M''(s_0).                             \tag{PE14}
\]
逐项分 \(v_i\) 的正负即可。令 \(s_0=\sqrt{\min(T,x,y)}\)。故在整个 \([s_0,T]\) 上 \(F''(s)-F''(s_0)=o(W^2)\)，否则取反例 \(s\) 仍适用上述两份差。PE6 和割线给 \(|F(s_0)-H_{4,m}|+s_0|F'(s_0)|\lesssim(s_0W)^2\)。积分两次得到
\[
 \frac{F(T)-H_{4,m}}{P^2}
             =\frac{F''(\sqrt{\min(x,y)})}{2W^2}+o(1).           \tag{PE15}
\]
右端更换取导点另用一次 PE14。这种写法允许 \(T\) 与 \(x,y\) 相差任意多档，没有累加一个随长宽比增长的误差。

用 §1.1 的 \(q=2,\ T=x'/2\) 实际整基变换。原、新两端的磁补偿平移均由 PE12 删除，费用 \(o((xx'y)^2)\)。模二换基不改满秩，故 PE15 的二次系数在 \(x,y\) 与 \(x',y\) 之间相差 \(o(1)\)。同理改另一长边。为避免中间旋转时任一对长空间边超出 H1，下面只经共同的较小边比较。

具体可在所有比较时先把两参考盒接到边长为 \(d=\min(x,y,x',y',T,T')\) 的方盒。例如改 \(x\) 到 \(d\) 用 \(T_{\rm aux}=d/2\)，中间三长乘积至多为 \(Txy\)，旋转后每对长边均不超过原乘积。改 \(y\) 到 \(d\) 同理。可固定参考三长方盒 \(T'=x'=y'=L_m\to\infty,\ L_m^3\le\epsilon^{-1/10^8}\)。于该盒取子列，按 \(z\) 的正紧段上 PE6 与割线界有局部一致收敛，极限记 \(D(z)\)。上述比较给所有长宽比同值。PE10 证毕。

## 4　长时间与短时间分别取正谱

### 4.1　三长边上的高能窗

改以 \(Z\) 为时间。此处 \(\mathbf m\) 为三根长圈上的磁图向量，\(e\) 为短圈接到三长圈的三位电向量。设
\[
 \begin{array}{ll}
 M_0=(C+7B)/8, & M_1=(C-B)/8=R/4,\\
 N_\pm=(A+3B\pm4D)/8, & K=(A-B)/8 .
 \end{array}                                                      \tag{PE16}
\]
单写 \(N_\pm\) 是高端函数，带 \(\mathbf m,\alpha\) 下标的 \(N_{\mathbf m,\alpha}\) 仍为 PE5 中未除体积的常数。作电 Fourier 反演得
\[
 \lim P^{-2}\big[\Phi_{\mathbf m,\alpha}(z)-N_{\mathbf m,\alpha}\big]
      =\begin{cases}
        M_0,&\mathbf m=0,\ \alpha=0,\\
        M_1,&\mathbf m=0,\ \alpha\ne0,\\
        N_+,&\mathbf m\ne0,\ \alpha=0,\\
        N_-,&\mathbf m\ne0,\ \alpha=\mathbf m,\\
        K,&\mathbf m\ne0,\ \alpha\notin\{0,\mathbf m\}.
      \end{cases}                                                  \tag{PE17}
\]
普通第一行与第二行适用任意三长边。由 H40 三维低窗的二阶和为 \(o(P^2)\)。下述能窗论证说明只留 H1 的普通高端亦同值。由此可独立导出 [H56、H60–61](../physical-hodge136/README.md)，不要求七次小伸缩的长宽比。

再以 \(T\) 为时间，静态图放在 \(X,Y,Z\) 上。若静态图为空，低窗二阶系数是 \(Y_0,Y_\parallel,Y_\perp\)。若静态图只有 \(XY\)，则 \(\alpha=0,\mathbf m\) 给 \((A+D)/2,(A-D)/2\)。若静态图有一边接 \(Z\)，这两份为 \((B+D)/2,(B-D)/2\)。其余六份在非空磁图上均为零。核对时，行空间中的四个电向量补成同一类秩二图，另四个均补成满秩。取 \(T,2T,3T\) 的二阶差，正性给
\[
    0\le |D|\le B\le A\le C,\qquad
    Y_0=M_0+3K,\quad Y_\parallel=M_1+3K,\quad
    Y_\perp=M_1-K.                                                \tag{PE18}
\]
最后三项用 PE9、PE11 及 PE16 直接相乘。PE18 第一串的顺序目前按**函数值**读取。

### 4.2　哪些不等式能逐个能窗使用

用花体记相应热测度，例如 \(\mathfrak C=d{\cal N}\) 是 [H64](../physical-hodge136/README.md) 的普通三维能量测度。PE17 的五份函数均为正测度的热变换，且
\[
 \boxed{\quad
  \mathfrak C+7\mathfrak B\ge0,\quad
  \mathfrak C-\mathfrak B\ge0,\quad
  \mathfrak A-\mathfrak B\ge0,\quad
  \mathfrak A+3\mathfrak B\ge4|\mathfrak D| .
 \quad}                                                          \tag{PE19}
\]
因此 \(\mathfrak A,\mathfrak Y_0,\mathfrak Y_\parallel\) 均非负。这里不从函数值的顺序擅自推出 \(\mathfrak B\ge0\) 或 \(\mathfrak Y_\perp\ge0\)。

证明如下。先取 PE17 的一个正投影，记扣常数后除 \(P^2\) 的极限为 \(f(z)\)。由 PE18 和 \(C(z)\lesssim z^{-6}\)，\(f(z)=O(z^{-6})\)。底层 \(v_i\ge-o(1)\)，
\[
             P^{-2}\sum v_i^2\delta_{v_i}
\]
在任意固定正时间的热积分由 PE6 一致上控。取局部弱极限 \(\nu\)，半时间控制右尾。因常数消失，在分布导数意义有 \(f''(z)=\int e^{-zE}d\nu(E)\)，进而为通常导数。可用 PE6 和割线界保证原函数的局部一致有界。\(f\) 凸且在无穷远趋零，故 \(f'\to0\)，从无穷端积分两次得 \(\nu(\{0\})=0\) 且
\[
             f(z)=\int_{E>0}e^{-zE}E^{-2}d\nu(E).
\]
此式也给出测度唯一性。带平移的有符号读数只要被同一正投影支配、其扣常数后极限在无穷远趋零，就同样成立，利用 \(|\nu_{\rm signed}|\le\nu\) 以及无穷远消去仿射项即可。故每个远离零点的连续能窗都可用实际谱读回。普通谱上，H40 的无标记高端热权趋于 \(C(z)\)，该正测度不在零点留质量。取任一电投影时的小正能尾由它支付，得到与 H51 相同截点的高端公式。磁谱只需先固定正窗，再送窗下端到零，未假设 T25 已在磁背景成立。

可见 H65 的 \(Y_0=0,\ Y_\parallel=Y_\perp=C/7\) 会给 \(A=B=-C/7\)。此反向表通过了普通非负投影，却会让单条磁边在一根长旁轴上的二阶差严格为负。PE1 已将短轴电位为零的下端从 \(3/7\) 提至 \(1/2\)，中性单扇区的下端为 \(1/8\)。

## 5　有理角、奇偶分母与正测度的除数分解

### 5.1　短生成圈实际变到哪一列

仍以短圈 \(Z\) 为时间，空间三长圈。令 \(\theta=(a,b,c)/q\)，\(q\ge1,\ (a,q)=1\)，可先置换长圈。几何平移用 PE12 的补偿形式，保留有理数代表，额外电插入为 \(e\)。记
\[
          d=(q,a,b,c)\pmod2,\qquad \beta=(a,b,c)\pmod2 .
\]
在 H46 的整基变换中取 \(al-qj=1\)。新短生成圈为 \(q Z_0-aX-bY-cW\)，模二列恰是 \(d\)。此处 \(Z_0\) 为带平移的短时间列，\(X,Y,W\) 为三长空间圈。新短边长 \(qz\)，长时间 \(x/q\)，三长乘积变成 \(P/q\)。原二周期矩阵按此整基合同，秩不变。由 PE12 删除新时间的各补偿平移，费用 \(o(P^2)\)。所以
\[
 \boxed{\;
 \lim P^{-2}\big[ Z_{m,\eta}^\theta(z)-H_{\rho,m}\big]
        =q^{-2}
       \begin{cases}
        C(qz),&\rho=0,\\
        A(qz),&\rho=2,\ \eta d=0,\\
        B(qz),&\rho=2,\ \eta d\ne0,\\
        D(qz),&\rho=4 .
       \end{cases}
 \;}                                                             \tag{PE20}
\]
所有分母固定后取层极限。任一素数幂总能找到互素分量，任一分母的单方向 \(\theta=(a/q)u,\ u\in\{0,1\}^3\setminus\{0\}\) 也适用。这里不靠单次 H46 宣称已处理所有混合分母且每个分量均不互素的角。

**普通电插入。** 当 \(\mathbf m=0,\ e\ne0\)，秩二的 \(\eta d=0\) 恰要求 \(q\) 偶且 \(e\cdot\beta=0\)。故 \(q\) 奇时，任一电扇区都给 \(q^{-2}M_i(qz)\)，\(i=0\) 或 1。\(q\) 偶时按 \(\alpha=0,\ \alpha=\beta,\ \alpha\notin\{0,\beta\}\) 依次给 \(q^{-2}\) 乘 \(Y_0,Y_\parallel,Y_\perp\) 在 \(qz\) 的值。后式逐项复得 H51。奇分母的多位电缝一般引入空间磁图，直接当普通电缝会漏掉 PE20 的中间一步。

**非空磁图。** 以三维二元向量叉积记 \(\mu\beta=\mathbf m\times\beta\)。满秩当且仅当 \(e\cdot\mathbf m=1\)。另四个 \(e\) 中，奇 \(q\) 时恰有 \(e=\mu\beta\) 给 \(A\)，偶 \(q\) 时恰在 \(\beta=\mathbf m\) 的情况下四个都给 \(A\)。其余均给 \(B\)。作电反演后，每个值都在 \(qz\) 处读取再乘 \(q^{-2}\)，内层函数如下。
\[
\begin{array}{c|c|c|c}
 &q\ {\rm odd}&q\ {\rm even},\ \beta=\mathbf m
                &q\ {\rm even},\ \beta\ne\mathbf m\\ \hline
 \alpha=0&N_+&N_++3K&N_+-K\\
 \alpha=\mathbf m&N_-&N_-+3K&N_--K\\
 \alpha\notin\{0,\mathbf m\}&(-1)^{\alpha\cdot\mu\beta}K&0&0
\end{array}                                                       \tag{PE21}
\]
末行的相位来自补偿一整圈。把分子加一个 \(q\) 时，奇分母会翻动相应的电符号，恰与 \(V_b(1)=U_{\mu(b)}\) 相容。

PE20–21 也逐窗成立。令 \(T_d\) 为能量 \(E\mapsto dE\) 的推前。以 \(q=2,\ \mathbf m=0,\ \beta=\alpha\ne0\) 的读数为例，
\[
     \tfrac14 T_2(\mathfrak M_1+3\mathfrak K)
              \le\mathfrak M_1\le \mathfrak C/7 .                 \tag{PE22}
\]
第一步用带缝投影的总变差，第二步用七份相同的非零扇区。故 \(\mathfrak K\) 绝对连续，密度 \(O(E^5)\)，由普通 \(d{\cal N}\) 的相同密度界直接代入。PE16、PE19 又给 \(\mathfrak A,\mathfrak B,\mathfrak D,\mathfrak N_\pm\) 相同的绝对密度上端。至此全部有界正能量区间的端点均无原子。

### 5.2　四个重复的不等式和一份公共余量

对上面的任一测度 \(\mathfrak F\)，定义
\[
       {\cal P}\mathfrak F=
          \sum_{\substack{d\ge1\\d\ {\rm odd}}}
                      \mu_{\rm ar}(d)d^{-2}T_d\mathfrak F ,
\]
\(\mu_{\rm ar}\) 为整数 Möbius 函数。定义 \(\mathfrak P_K={\cal P}\mathfrak K\)，并对
\(\mathfrak F\in\{\mathfrak M_0,\mathfrak M_1,\mathfrak N_+,\mathfrak N_-\}\)
置
\[
   \mathfrak Q_F={\cal P}\mathfrak F-
                      \tfrac14 T_2({\cal P}\mathfrak F+3\mathfrak P_K).
\]
则有
\[
 \boxed{\begin{split}
 &\mathfrak P_K\ge0,\qquad \mathfrak Q_F\ge0,\\
 &\mathfrak K=\sum_{d\ {\rm odd}} d^{-2}T_d\mathfrak P_K,\\
 &\mathfrak F=\sum_{d\ge1}d^{-2}T_d\mathfrak Q_F
                    +3\sum_{2\mid d}d^{-2}T_d\mathfrak P_K .
 \end{split}}                                                     \tag{PE23}
\]
这里 \(d\) 均为正整数。四份最后一项是同一份正测度。

证明时对 \(\mathfrak M_0\) 任取非零二元方向 \(u\)，对 \(\mathfrak M_1\) 取 \(u=\alpha\)，对磁投影取 \(u=\mathbf m\)。最后一种情形补偿一整圈为恒等，因 \(\mu\mathbf m=0\)。沿所取方向用有理角 \(a/q\)。奇分母给原测度，偶分母给原测度加 \(3\mathfrak K\)，均再作 \(q^{-2}T_q\)。对 PE21 末行取同一 \(u=\mathbf m\)，奇分母给 \(\mathfrak K\)，偶分母为零。对 \(Q=\operatorname{lcm}(1,\ldots,J)\) 在该方向作有限群角色投影，取余数 1 并乘 \(Q\)。每个确切阶 \(q\mid Q\) 的相位和为 \(\mu_{\rm ar}(q)\)，故正能窗上的非负读数趋于 \(\mathfrak Q_F\) 或 \(\mathfrak P_K\)。只用共同细分格的有限循环群，不需要给磁频率先指定连续极限动量。由 PE22 后的密度上端，在 \([0,L]\) 上每一项总变差至多 \(C L^6 q^{-8}\)，故能逐项送限。最后在奇数上除数反演，再对 \(I-\frac14T_2\) 作几何反演，得到后两式。

特别地，若 \(\mathfrak K\ne0\)，则它在每个奇数倍上有 \(d^{-2}\) 传递，且每份 \(\mathfrak F\) 均满足
\[
        \mathfrak F\ \ge\ 3\sum_{j\ge1}4^{-j}T_{2^j}\mathfrak K .
                                                                    \tag{PE24}
\]
这是把 PE23 末项按 \(d\) 的二进赋值分组。H64c 的单个电通量位等于一时，原测度为 \(4\mathfrak M_1\)。PE23 允许分别检验整个电角色及磁投影，保留同一份 \(\mathfrak P_K\)。

### 5.3　再加有限余类能否自动改进 PE23

在这些高端有理角读数上，可以反向构造非负的模数分布。以下只在每个有限频率商上使用均匀余数 \(p\)，可让所有模数由同一公倍数投影。

* 每份 \(\mathfrak Q_F\) 的第 \(d\) 项在能量 \(dE\) 处给权 \(d^{-2}\)，频率取 \(dp\)。确切阶 \(q\) 的相位平均仅在 \(q\mid d\) 时为一。
* 公共余量取 \(d=2r\)。在 \(\mathfrak M_1\) 选 \(u=\alpha\)，在 \(\mathfrak N_\pm\) 选 \(u=\mathbf m\)。把三份 \(d^{-2}\) 分给 \(r(2p+\gamma)\)，\(\gamma\) 遍历二元平面 \(u^\perp\) 的三个非零元素。对 \(\mathfrak M_0\) 三份均取 \(\gamma=0\)。当 \(q\nmid d\) 时为零。\(q\mid r\) 时三个相位和为 3。\(q\mid 2r,\ q\nmid r\) 时，和为 \(4{\bf1}_{\beta=u}-1\)，中性情形仍为 3。后一种恰对应 \(q\) 偶且 \(d/q\) 奇，正好给 \(+3K\) 或 \(-K\) 的修正。
* PE21 末行的 \(\mathfrak K\) 只用奇数 \(d\)，频率 \(d(p+\mu\alpha/2)\)，二元向量先取 0、1 整代表。此时奇分母的相位为 \((-1)^{\alpha\cdot\mu\beta}\)，偶分母均无贡献。

因而 PE23 已能实现 PE20–21 中的全部有限余类正性，也给出了未直接换轴的混合分母的一种相容代数延拓。这一步没有给出相同频率在连续动量中的精确位置、原层整数重数或共同四维正核。

## 6　将 H42 的两侧下端分到实际扇区

### 6.1　保留当层两长边的真实减法

设 \(V=xy,\ \sigma_2=\min(x,y)\to\infty\)，短边记作 \(z\)。在 PE10 的长时间读法中固定一个静态图 \(\mu\) 与一个电投影 \(\alpha\)，以 \(J(z)\) 表示其二阶系数，即 PE18 前所列的 \(Y_c,(A\pm D)/2,(B\pm D)/2\) 或零。记
\[
 U_i(z)=v_i(x,y,z)/V,\qquad a(z)=a_m(x,y,z)/V,\qquad
 Q=u_m^4P_{\rm press}(\infty,\infty,u_mx,u_my).
\]
普通 \(a(z)\) 在所有扇区共用。写 \(b=a(\tau)\)，其中 \(0<\tau<z\)。先有 \(0\le Q\le b/\tau,\ a(z)\le zb/\tau\)。这里还有只比较**同盒相对值**的严格改进。记 \({\cal P}_m\) 为以上述 \(u_m\) 作单位的共同减法后压强。令 \(\delta_x=(\tau/x)^2,\ \delta_y=(\tau/y)^2\)，在 \(x,y\ge\tau\) 时，[第 85 轮 P3](../../2026-12-12/physical-thermal85/PRESSURE.md) 允许其余边为无穷，故
\[
\begin{aligned}
  Q&\le \delta_x{\cal P}_m(\infty,\infty,\tau,y)
       +(1-\delta_x){\cal P}_m(\infty,\infty,\infty,y)\\
   &\le \delta_x{\cal P}_m(\infty,\infty,\tau,y)
       +(1-\delta_x)\delta_y{\cal P}_m(\infty,\infty,\infty,\tau)\\
   &\le (\delta_x+\delta_y-\delta_x\delta_y)
                                 {\cal P}_m(\infty,x,y,\tau).
\end{aligned}
\]
最后一行只把两个右端各自缺少的有限轴补回，用逐轴单调。因此
\[
 \boxed{\quad Q\le\frac b\tau(\delta_x+\delta_y-\delta_x\delta_y)
                  \le 2\tau b/\sigma_2^2 .\quad}                \tag{PE25a}
\]
这一步无需 \(Q\sqrt{h_m}\to0\)，也没有改变压强的共同四体积减法。

在该投影内按 \(v_i\) 从小到大排。若 \(z'>z\)，\(R_*=(z'-\tau)/(z-\tau)\)，有
\[
 \boxed{
 R_*^{-1}[U_i(z)+a(\tau)+(z-\tau)Q]
 \ \le\ U_i(z')+a(\tau)+(z'-\tau)Q
 \ \le\ R_*[U_i(z)+a(\tau)+(z-\tau)Q] .}                         \tag{PE25}
\]
普通情形见 [H41](../physical-hodge136/README.md)。静态磁图或电投影的依据是 [R1–4](../../2026-12-12/physical-thermal85/ROOTS.md) 的幂和证明。沿 \(z\) 复化时，把电投影作八项反演，每一项都是相应静态磁核的酉闭合。其模由实部的普通矩形上控，八个系数的绝对值和为一。扣 \(VzQ\) 的共同直线后，每个正整数 \(k\) 及固定 \(\eta_0>0\) 的幂和在 \(\Re z>\tau\) 的紧竖带上模至多
\(C\exp[k\eta_0 V(a(\tau)-\tau Q)]\)，由普通首指数扣直线后非增得到。实轴有正整数重数，普通紧窗给尾界，矩形电扭迹连续，故 R3 的行列式、R4 的象限与按序积分逐项适用。空投影无须配对。这里用普通首指数作统一复上端，未要求磁首指数自身满足压强单调。

### 6.2　磁投影可用的小窗

为避免将普通 T25 用到磁谱，取 \(s=\sqrt{\sigma_2}\)，\(P_s=sV\)，\(I_s=\{v_i\le1/s\}\) 限在该投影内。在 \(sV\) 超过 §3 的展示范围时，直接核对如下。PE10 的单边式仅在 \(T=s,2s,\dots,5s\) 需将长边重读为时间。每对长空间边的乘积至多 \(O(V)\)，因为 \(s\le \min(x,y)\)。H7、H15 和 H48 的三长乘积允许 \(O(V^{3/2})\)。PE15 的比较以不超过 \(s\) 的较小边作中间盒。因此 \(s=\sqrt{\sigma_2}\) 可以使用。于是
\[
 \# I_s=N_{\mathbf m,\alpha}+o(P_s^2),\qquad
 \sum_{I_s}U_i=o(P_s),\qquad
 \sum_{I_s}U_i^2=2J(z)+o(1).                                      \tag{PE26}
\]
证明取 \(p_i=e^{-s v_i}\)，最大值至多 \(1+o(1)\)。在 PE10 作正投影，三点、五点各取二阶、四阶差，得
\[
 \sum p_i(1-p_i)^2=(2J+o(1))P_s^2,\qquad
 \sum p_i(1-p_i)^4=o(P_s^2).
\]
因 \(p_i<e^{-1}\) 的总热权为 \(o(P_s^2)\)，在余下的 \(I_s\) 上有
\(\sum |1-p_i|^3=o(P_s^2)\)，用两式的 Cauchy 即得。以 \(3p-3p^2+p^3\) 计数，以 \(p(1-p)^2\) 计平方，误差均由该三次和支付。最后在时间 \(s\) 展开原投影到二次得到一次和。对普通投影，改用 H40 的 \(I=\{w_i\le V^{-6}\}\) 也有 PE26，计数误差改为 \(O(\log V)\)，一次和用 §3.1 的 \(O(V)=o(P_s)\)。

### 6.3　逆向比较与副本计数

固定 \(r>1\)，在 PE25 取 \(z'=rz\)。如
\[
 U_i(z)>2R_*[a(\tau)+rz Q],
\]
便有 \(U_i(z)/(2R_*)\le U_i(rz)\le R_*U_i(z)+(R_*-1)a(\tau)\)。用不超过 \(r\) 的最大二次幂 \(D_r\) 改物理单位。初端 \(v_i\le1/s\)，故各末端 \(D_r v_i(rz)=o(1)\) 对每个固定 \(r\) 成立。PE6 在新层单位时间给
\[
 \limsup_m\sum_{\substack{I_s\\U_i(z)>2R_*[a(\tau)+rzQ]}}
                 U_i(z)^2
     \le C_{\tau,z}R_*^2D_r^{-6}\lesssim_{\tau,z}r^{-4}.            \tag{PE27}
\]
常数不依赖固定 \(r\)，所需起始层可以依赖它。普通 \(I\) 的 [H41](../physical-hodge136/README.md) 在整个 \(r\le\sigma_2\) 一致，因 \(r^2(V^{-6}+Va(\tau))=o(1)\)。PE25a 立刻将这段内的截点降到 \(C_{\tau,z}rb\)。§9.2 通过多段逆向比较再降到 \(C_{\tau,z}(1+\log r)^2b\)。

若 \(J(z)>0\)，先固定足够大 \(r\)，再用 \(Q\le a(\tau)/\tau\)，则 \(|U_i(z)|\le C a(\tau)\) 内有正量的平方和。故绝对一次和至少 \(c/a(\tau)\)。有符号一次和为 \(o(P_s)=o(1/a(\tau))\)，因 \(P_s a(\tau)\to0\)。负端每份 \(-U_i\le a(z)\)，正端超过 \(C'a(\tau)\) 的一次和至多 \(\sum U_i^2/(C'a(\tau))\)。取 \(C'\) 足够大，得到
\[
 \boxed{\begin{split}
 \#\{i:v_i<0\}&\gtrsim\frac{1}{a(\tau)a(z)},\\
 \#\{i:0<v_i\le C'Va(\tau)\}&\gtrsim\frac{1}{a(\tau)^2},\\
 N_{\mathbf m,\alpha}\,a(\tau)a(z)&\gtrsim1 .
 \end{split}}                                                     \tag{PE28}
\]
计数限在同一投影内，常数可依赖 \(J(z)>0\) 和 \(\tau,z\)。零压强可先用 PE27 与正平方和排除。因 \(Va(\tau)\ll V^{-6}\)，普通副本全部在 H40 的 \(I\) 内，三个平移整数恰为零。磁背景的计数没有赋予普通整动量。磁投影不足 \(O(P_s^2)\) 的计数误差乘 \(a(\tau)a(z)\) 后消失。

特别有以下几种可在原表上拒绝反设的检验。

* 普通 \(\alpha=0\) 总有 \(J=Y_0\ge C/8>0\)。PE28 两侧至少各有 \(c\epsilon^{-0.96}\) 个全电中性的真实零动量副本。
* 若任何一个固定正窗中 \(\mathfrak M_1\) 非零，则 \(M_1(z)>0\) 对一切 \(z>0\) 成立。于是 \(Y_\parallel=M_1+3K>0\)，可用普通 \(\alpha=(0,0,1)\)。由 PE5 得 \(\liminf m_m^{\rm el}a(\tau)a(z)>0\)。这保留了两个不同的压强因子。
* 如 \(A(z)>0\)，则在静态 \(XY\) 的两份系数中至少一份为正，从而 \(H_{2,m}a(\tau)a(z)\gtrsim1\)。更细分时，\(A(z)\pm D(z)>0\) 强迫 \((H_{2,m}\pm H_{4,m})a(\tau)a(z)\gtrsim1\)。含短边的磁图把 \(A\) 换为 \(B\)。若 \(H_{2,m}a(\tau)^2\to0\)，这条给 \(A=B=D=0\)，因而普通八份二阶质量均为 \(C/8\)，而非全归中性。

### 6.4　配对协方差与多余减法的代价

两个固定短边的 \(I_s\) 各按序取相同数量，取两者较小值即可。少掉的 \(o(P_s^2)\) 项因 \(|U_i|\lesssim1/P_s\) 对二阶和无影响。令 \(f_i=U_i(z),\ g_i=U_i(z')\)，\(c_R=(R_*-1)^2/R_*\)。PE25 两端的非负距离相乘后求和，得
\[
 (R_*+R_*^{-1})\sum f_i g_i
 \ \ge\ 2J(z)+2J(z')-
 c_R N_{\mathbf m,\alpha} a(\tau)
       [a(\tau)+(z+z'-2\tau)Q]+o(1).                            \tag{PE29}
\]
实际两向距离使用
\(g_i-f_i\le(R_*-1)(f_i+a(\tau))\) 以及
\(g_i-f_i\ge-(1-R_*^{-1})(f_i+a(\tau))-(R_*-R_*^{-1})Q(z-\tau)\)。
一次项由 PE26 与 \(P_s a(\tau)=o(1)\) 消去，故常数项确为 PE29。置 \(v=\sqrt{2J}\)，再用 Cauchy，
\[
 \liminf_m N_{\mathbf m,\alpha}a(\tau)
       [a(\tau)+(z+z'-2\tau)Q]
 \ge \frac{(z-\tau)(z'-\tau)}{(z'-z)^2}(v(z)-v(z'))^2-v(z)v(z').
                                                                     \tag{PE30}
\]
对普通全谱即为 H43–44。若在正值点送 \(z'\downarrow z\)，右端变为 \((z-\tau)^2v'(z)^2-v(z)^2\)。左端括号此时变为 \(a(\tau)+2(z-\tau)Q\)。在 PE25 的有限层下比较中直接去掉 \(Q(z-\tau)\) 会改变不等式。到 PE30 的**乘积下极限**处，PE25a 使括号与 \(a(\tau)\) 之比趋一，可精确改为 \(\liminf N_{\mathbf m,\alpha}a(\tau)^2\)，即使这个下极限为无穷也成立。PE29 的加性 \(o(1)\) 则不能用该比值直接替换。

## 7　把时间伸到真实首指数的倒数

这一节不设 \(h_ma(\tau)^2=O(1)\)，也不要求 [第 115 轮 P8](../physical-pressure115/README.md) 的压强小量条件。固定 \(0<\tau<z\)，沿一列两长空间 \(x,y\)，记
\[
    b=a(\tau)>0,\qquad \zeta=\lim Q/b=0,\qquad
    T_s=s/(Vb),\quad s>0 .
\]
这里的 \(b\) 是同盒首指数除以 \(V\)，不同于单位立方的 \(b_m\)。\(\zeta=0\) 是 PE25a 的结论，下文保留符号到换轴后以便核查费用。\(T_s\) 可以远超 H1 的长边工作区。以下只对**同一空间谱**用这个时长，在换轴端另用 [P3](../../2026-12-12/physical-thermal85/PRESSURE.md) 控制真实压强。

### 7.1　先按平方和取限，再复原全部正时间

对 §6 任一投影 \(\gamma=(\mathbf m,\alpha)\)，取 \(I_{s_0}\) 如 PE26，\(s_0=\sqrt{\sigma_2}\)。记
\[
       \omega_{m,\gamma,z}=\sum_{I_{s_0}} U_i(z)^2
                                     \delta_{U_i(z)/b}.
\]
PE27 先固定 \(r\) 后放大给紧性，负端在 \([-z/\tau,0]\) 内。任一共同弱极限 \(\omega_{\gamma,z}\) 有总质量 \(2J(z)\)，可有零原子。对任意 \(s>0\)，
\[
 \boxed{\begin{split}
 F_\gamma(s,z)&=\lim b^2[\Phi_{\mathbf m,\alpha}(T_s;x,y,z)
                                        -N_{\mathbf m,\alpha}]\\
   &=\int \frac{e^{-su}-1+su}{u^2}\,d\omega_{\gamma,z}(u),\\
 0\ \le\ F_\gamma(s,z)&\le s^2J(z)
                        \exp\{s(\zeta z+\tau/z)\},\qquad
 \lim_{s\downarrow0}F_\gamma(s,z)/s^2=J(z).
 \end{split}}                                                     \tag{PE31}
\]
积分核在零处取 \(s^2/2\)。证明时 \(T_s\gg s_0\)，窗外正根在 \(s_0\) 的总热权已是 \(o((s_0V)^2)\)。计数误差乘 \(b^2\)、一次项乘 \(sb\) 后均消失。按 P3，
\[
   0\le a(u)-uQ\le (\tau/u)(b-\tau Q)\qquad(u\ge\tau).
                                                                    \tag{PE32}
\]
因此极限支撑左端至少为 \(-\zeta z-\tau/z\)，给出 PE31 的指数。积分核对正半轴有界，故不要求未加权的副本经验律紧。可先在可数稠密的 \(z\) 上共同取限。下面用到的两位投影沿 \(z\) 是凸函数，并在正紧段有界，故极限延到所有 \(z>\tau\)。若要保留一般 \(\gamma\)，沿 \(z\) 作电反演后用相应无电插入的二阶导和割线即可。

### 7.2　换轴后的支撑和任意整数分母

只在普通谱中固定短轴电角色位 \(\alpha_Z=\xi\in\{0,1\}\)，把 PE31 对该位相加得 \(F_\xi\)，常数 \(N_\xi=(h_m+(-1)^\xi H_{2,m})/2\)，二阶系数
\[
        R_0=Y_0+3Y_\perp,\qquad R_1=Y_\parallel+3Y_\perp .
\]
换轴到时间 \(z\)、空间 \((T_s,x,y)\)，投影为沿 \(T_s\) 一位等于 \(\xi\)。沿这根最长空间圈插 \(p/q\) 周平移，\((p,q)=1\)。两圈内的整基变换保持这张电图，任意整数 \(q\ge1\) 均不产生磁图。记所得迹为 \(\Psi_{m,\xi}^{p/q}\)，则
\[
        \lim b^2[\Psi_{m,\xi}^{p/q}(z;T_s,x,y)-N_\xi]
                        = F_\xi(s/q,qz).                          \tag{PE33}
\]
确实新时间为 \(T_s/q\)，新短空间为 \(qz\)，只带一道平移。固定 \(q\) 后，在 \(s_0\) 的非零平移热权由 PE6、PE12 控制为 \(O_q((s_0V)^2)\)，增加时长至 \(T_s/q\) 至多乘 \(e^{s a(qz)/(qb)}=O_{q,s,z}(1)\)。再乘 \(b^2\) 即为 \(o(1)\)。这里没有在三根均长且乘积 \(s/b\) 的盒上直接套用 H7。

在时间 \(z\) 方向，原普通首指数是 \(V a(T_s)\)，按 PE32，
\[
             0\le Va(T_s)-sQ/b\le \tau(Vb)^2/s .
\]
故下列为支撑在 \([-s\zeta,\infty)\) 的正测度及其热变换，
\[
   \partial_z^2F_\xi(s,z)=\int e^{-zE}d\nu_\xi(s;E),\qquad z>\tau.
\]
在底层给每份谱根权 \(b^2v_i^2\)，短时间的正中心二阶差给任一 \(z>\tau\) 的热积分界。较短时间给尾界，分布求导辨认极限。带相位测度的总变差由这同一份无移位测度支配。于是 PE33 的二阶导对应 \(q^2T_q\nu_\xi(s/q)\)，特别
\[
 \boxed{\quad
    \Pi_\xi(s)=\sum_{q\ge1}\mu_{\rm ar}(q)\,q^2 T_q\nu_\xi(s/q)\ \ge0,
    \qquad
    \nu_\xi(s)=\sum_{q\ge1}q^2 T_q\Pi_\xi(s/q).
 \quad}                                                          \tag{PE34}
\]
对确切阶分组，证明同 PE23 的余数一投影。核对收敛时，取 \(0<\delta<z-\tau\)，对 \(F_\xi(s/q,qz)\) 用步长 \(\delta\) 的中心二阶差上控其二阶导。三个点按 PE31 及 \(R_\xi(t)\le C(t)\lesssim t^{-6}\) 共付 \(O_{s,z,\delta}(q^{-8})\)，双重和由 \(\sum_{p,q}(pq)^{-8}\) 支付。每项的左端均不低于 \(-s\zeta\)。

因 \(\zeta=0\)，PE31 给 \(F_\xi(s,z)\to0\) 于 \(z\to\infty\)。按 §4.2 可从无穷端积分两次，得 \(F_\xi(s,\cdot)\) 本身为正测度热变换，记其测度为 \(\mathfrak F_\xi(s)\)。于是
\[
           \sum_{q\ge1}\mu_{\rm ar}(q)T_q
                              \mathfrak F_\xi(s/q)\ge0 .          \tag{PE35}
\]
在小 \(s\) 的二次项上，这回到 H64c。PE31–35 保留所有 \(s>0\) 的指数读数，并未预先把每个高次项当作正测度。这里去掉负能量区间有 PE25a 的同盒依据。

## 8　一个四阶动量检验与它所需的额外输入

[第 115 轮 P40](../physical-pressure115/README.md) 达到了 P27 的系数 4，并且短时间的标量函数完全单调。下面说明只要在**热秩尺度**多得到一个二阶和四阶位移公式，就会排除这份取等例。这个额外公式尚未从 H1 或 PE31 推出。以下写成独立条件命题，以免把两个尺度混用。

### 8.1　只需两个真实位移分量的导数

设概率律 \(\pi\) 支撑在 \([-4,1]\)，均值零，\(k>0\)。短边为 \(t\)，实位移为 \(\mathbf r\in\mathbb R^3\)。假定对某个固定 \(s>0\) 存在正的能量、动量联合热测度，其变换
\(\int e^{-tE+i\mathbf r\cdot\mathbf p}\,d\Lambda_s(E,\mathbf p)\)
在 \(t>0\) 的值及在 \(\mathbf r=0\) 的 \(\Delta_{\mathbf r},\Delta_{\mathbf r}^2\) 与下式相同，
\[
       \int\exp\!\left\{\frac{sk\,t\,y}
                       {(t^2+|\mathbf r|^2)^2}\right\}d\pi(y).
                                                                    \tag{PE36}
\]
能量有有限下端，所用热矩均存在。实际只需 \(\mathbf r=0\) 的三份读数，四阶混合导数至多同时用到两个分量。PE36 的二次系数与 [D40](../../2026-12-14/physical-double109/THREE.md) 在 \(C(t)=c t^{-6}\) 的情形相符。D40 只给相应的二次系数，不能据此宣布全部指数读数服从 PE36。

在这个条件下，
\[
             \boxed{\qquad \int y^2\,d\pi(y)\le576/163<4 .\qquad} \tag{PE37}
\]
因此若 [P22、P27–28](../physical-pressure115/README.md) 的尺度律确为 \(\xi_t=k y/t^3\)，\(C(t)=c t^{-6}\)，并满足 PE36，就必须 \(k^2\ge163c/288\)。P40 的 \(4/5\) 在 1 和 \(1/5\) 在 \(-4\) 给二阶矩 4，直接违反 PE37。

### 8.2　用一个平方给出有理数证书

取 \(\lambda=19/22\)，检测非负权 \((\lambda E^2-|\mathbf p|^2)^2\)。将 PE36 展开，\(j=0,1,2\) 时
\[
 (-\Delta_{\mathbf r})^j
       \frac{t^n}{(t^2+|\mathbf r|^2)^{2n}}\bigg|_{\mathbf r=0}
      =(2j+1)!\binom{2n+j-1}{j}t^{-3n-2j}.
\]
常数项落在 \(E=0\)，一次项因均值零消失。用 \(t^{-a}\) 对应的密度 \(E^{a-1}/(a-1)!\)，在 \(E>0\) 上该平方权的能量密度为
\[
  E^3 X^2\int L_X(y)d\pi(y),\qquad X=skE^3,\qquad
  L_X(y)=\sum_{n\ge2}
       \frac{B_n X^{n-2} y^n}{n!(3n-1)!},
\]
\[
 B_n=\lambda^2-\frac{8\lambda}{3n+1}
                 +\frac{40(2n+1)}{(3n+1)(3n+2)(3n+3)} .          \tag{PE38}
\]
逐项绝对热积分有阶乘上端，故可用热变换唯一性。密度连续，任一 \(X>0\) 都可检测。取 \(X=504\)，有
\[
   10^6 L_{504}(y)
       \le -228+1530y+489(1-y)(4+y)\qquad(-4\le y\le1).          \tag{PE39}
\]
[check.py](check.py) 用有理数把右减左截到 14 次，在 \([-4,1]\) 的二分子段检查 Bernstein 系数正下端。尾部从 \(n=15\) 起用 \(|B_n|\le4\)，绝对首项上端 \(4\cdot504^{13}4^{15}/(15!44!)\)，后续比至多 \(2016/(16\cdot45\cdot46\cdot47)<1/2\)。故乘 \(10^6\) 后尾误差远小于 \(10^{-6}\)。对 PE39 积分，非负的左边给 \(0\le -228+489(4-\int y^2d\pi)\)，即 PE37。该检验不需先假定光锥支撑。

### 8.3　有尺度漂移时的平均版本

若对所有 \(s,t>0\) 有同样的联合正性，PE36 中的 \(\pi\) 允许随 \(R=(t^2+|\mathbf r|^2)^{1/2}\) 改成 \(\pi_R\)，均值仍为零、支撑仍为 \([-4,1]\)，则 PE37 给出长对数区间上的方差平均上端。为明确这一变体的正则性，在这里要求整个实位移变换满足该表达式，且 \(t\mapsto\pi_t\) 可测。将 \((s,t,\mathbf r)\) 换为 \((u^3s,ut,u\mathbf r)\)，在任意对数长度趋于无穷的区间上按 \(du/u\) 作归一平均。对 \(u\mapsto uR\) 的平移只损失两个端段，故任何平均律弱聚点 \(\bar\pi\) 都同时给出所有固定 \(s,t,\mathbf r\) 的 PE36。正性对平均及此极限保留。具体地，先固定一个正时间，将联合测度乘该时间热权。能量若起于零，较短时间上端给右尾紧性，动量用极限特征函数在零的连续性。再换各正时间即可。此平均版本取非负能量。得到的 PE36 实位移函数在零处解析，非负偶差与 Fatou 给所需四阶热矩。因此
\[
  \limsup_{\log(b/a)\to\infty}
       \frac{\int_a^b \left(\int y^2d\pi_u\right)\,du/u}
            {\log(b/a)}\le576/163 .
\]
这只在所述强化假设下成立。PE31 给的是另一种一般压力尺度上的带补偿极限，既未给出 \([-4,1]\) 的统一归一，也未证明 PE36 的四阶位移关系。

## 9　按同一热秩预算改进压强下端

### 9.1　无需压强幂律的两点与微分检验

对普通电中性取一次，对只有短轴带电的投影取七次。这里是对七份相同的不等式求和，没有把一份实际副本计成七种不同的物理状态。PE5 中两个常数的组合恰为 \(h_m\)。相应的系数组合为
\[
 \widehat C=Y_0+7Y_\parallel=C+24K,\qquad
 \widehat v=\sqrt{2\widehat C},\qquad
 H_\tau=a(\tau)+(z+z'-2\tau)Q .                                   \tag{PE40}
\]
由 PE19，\(\widehat C\) 是正测度的热变换。若 \(\mathfrak K\ne0\)，则 \(\widehat C(z)>C(z)\) 于每个 \(z>0\)。仍取 \(R_*=(z'-\tau)/(z-\tau)>1\)，有
\[
 \boxed{\begin{split}
 \liminf h_m a(z) H_\tau
     &\ \ge\ \frac{\widehat C(z)-R_*^2\widehat C(z')}{R_*-1},\\
 \liminf h_m a(\tau) H_\tau
     &\ \ge\ \frac{R_*}{(R_*-1)^2}
            [\widehat v(z)-\widehat v(z')]^2-\widehat v(z)\widehat v(z').
 \end{split}}                                                     \tag{PE41}
\]
首行保留了 \(a(z)\) 本身。对充分大的固定 \(z'\) 右端严格正，因为 \(K\le M_1\le C/8\) 给 \(\widehat C(z')=O((z')^{-6})\)。

第二行把 PE29 在上述两份直和上相加，再对直和一次用 Cauchy。首行沿 [P26](../physical-pressure115/README.md) 的方向作真实减法。在 PE29 的公共编号上令 \(L=(R_*-1)H_\tau\)，
\(D_i=R_*g_i-f_i+L\ge0\) 由 PE25 给出。逐份有
\[
    f_i^2-R_*^2g_i^2\le 2f_i(f_i-R_*g_i)
                =2f_i(L-D_i)\le 2f_iL+2a(z)D_i.
\]
在直和上 \(\sum D_i=h_m L+o(1/b)\)，使用 PE26 与 \(bP_{s_0}\to0\)，且 \(a(z)\lesssim b\)、\(L\lesssim b\)。因此首行成立。送 \(z'\downarrow z\)，两行分别成为
\[
 \begin{split}
 \liminf h_m a(z)[a(\tau)+2(z-\tau)Q]
      &\ge -(z-\tau)\widehat C'(z)-2\widehat C(z),\\
 \liminf h_m a(\tau)[a(\tau)+2(z-\tau)Q]
      &\ge (z-\tau)^2\widehat v'(z)^2-\widehat v(z)^2 .
 \end{split}                                                      \tag{PE42}
\]
由 PE25a，PE41 与 PE42 的两行左端均可依次换成
\[
       \boxed{\quad \liminf h_m a(z)a(\tau),\qquad
                      \liminf h_m a(\tau)^2 .\quad}               \tag{PE41a}
\]
可将 \(\widehat C\) 与原 \(C\) 的检验并用。在具体两点上差的符号应实际计算。

### 9.2　同盒的有限层尾界与极限全阶矩

沿 §7，PE25a 已给 \(\zeta=0\)。即使 \(a(u)/b\) 的极限只有 PE32 给出的 \(\tau/u\) 上端，也有
\[
              \int e^{c_{\tau,z}\sqrt{|u|}}\,d\omega_{\gamma,z}(u)
                                     <\infty .                   \tag{PE43}
\]
因此 PE31 在 \(s=0\) 的全部右导数存在。这个结论不主张矩级数在零点有正收敛半径。

证明时固定 \(k\ge2\)，\(t_j=2^j z,\ \lambda_j=\max(\tau,t_j/k)\)，\(0\le j<k\)。以 \(\lambda_j\) 作 PE25 左端，
\(R_j=(2t_j-\lambda_j)/(t_j-\lambda_j)\)，\(\Gamma_j=\prod_{i<j}R_i\)。在 \(\lambda_i=\tau\) 的初段直接相消，随后 \(R_i/2=1+1/(2(k-1))\)。于是 \(\Gamma_j\le C_{\tau,z}2^j\)。按序迭代下比较，得到
\[
 U_i(z)\le\Gamma_k U_i(t_k)+
 \sum_{j<k}\Gamma_j\{(R_j-1)a(\lambda_j)
                         +(R_j^2-1)(t_j-\lambda_j)Q\}.
\]
令 \(r=2^k\le\sigma_2\)。由 PE32，\(a(\lambda_j)\le b\tau/\lambda_j+\lambda_j Q\)，且 \(\tau/\lambda_j\le k\tau/t_j\)。因此除 \(b\) 后，和至多
\(C_{\tau,z}(k^2+r^2Q/b)\le C'_{\tau,z}(k+1)^2\)，后一步用 PE25a。故在 \(U_i(z)>2C'_{\tau,z}(k+1)^2 b\) 上，\(U_i(t_k)\ge U_i(z)/(2\Gamma_k)\)。同时由 PE25 的上比较，\(U_i(t_k)\le C_{\tau,z}r[U_i(z)+b]\)，因各步 \(a(\lambda_j)\lesssim b\) 且 \(\Gamma_j\ge2^j\)。如 PE27，末端换到 \(r\) 倍单位。对普通 \(I\)，整段 \(r|v_i(t_k)|\lesssim r^2(V^{-6}+Vb)=o(1)\) 于上述正端。对磁 \(I_{s_0}\)，在 \(r\le \sigma_2^{1/4}\) 有 \(r^2/s_0\le1\)，同一能量有界即可。PE6 在该层单位时间给末端平方和上端。取 \(r\) 下方的二次幂并将小 \(r\) 并入常数，得
\[
 \boxed{\quad
   \sum_{\substack{i\in I\ {\rm or}\ I_{s_0}\\
                    U_i(z)>C_{\tau,z}(1+\log r)^2 b}}
                  U_i(z)^2\ \lesssim_{\tau,z} r^{-4},
 \quad
 \begin{array}{ll}
    1\le r\le\sigma_2 &\text{普通 } I,\\
    1\le r\le\sigma_2^{1/4}&\text{磁 } I_{s_0}.
 \end{array}
 \quad}                                                          \tag{PE43a}
\]
这里 \(s_0=\sqrt{\sigma_2}\)。层移至多 \(\log_2\sigma_2\)，在 H1 辅助层移余量内。传给任一固定开尾窗后在极限测度上逐个 \(k\) 相加即 PE43。

### 9.3　比一次幂快的压强曲线和显式常数

继续固定 \(b=a(\tau)\) 作为归一。设存在 \(t_0\ge0\) 和 \(1<\kappa\le3,\ d_*>0\) 使同一列上每个固定 \(t>t_0\) 都有
\[
     \limsup_m a(t)/b\le d_*(t-t_0)^{-\kappa}.                    \tag{PE44}
\]
该条件本身蕴含 \(Q/b\to0\)。若 \(t_0<\tau\)，则也在 \(t_0<t\le\tau\) 上先取任一固定更小的左端，PE44 使其 \(a/b\) 有界。故 PE31–35 按原来的 \(b\) 在 \(t>t_0\) 上取限仍成立。若 \(t_0\ge\tau\)，只需限制取值区间。置
\[
 \Theta=\frac{\pi}{1+\kappa},\qquad
 L(t)=d_*\sec^{\,1+\kappa}(\Theta)(t-t_0)^{-\kappa}.
\]
则任何 §6 投影都满足
\[
 \boxed{\quad
 \sup\operatorname{supp}\omega_{\gamma,t}\le L(t),\qquad
 2J(t)\le L(t)\liminf_m N_{\mathbf m,\alpha}\, b\,a(t),\qquad
 2[C(t)+24K(t)]\le L(t)\liminf_m h_m\, b\,a(t) .
 \quad}                                                          \tag{PE45}
\]
空测度的支撑项略去。这里不预设 \(h_m b^2\) 有上端。最后一式直接对 PE40 的直和使用后面的证明，避免把两个不同的下极限错误相加。

**先作不带锐常数的截断。** 在 PE43 的证明中改用 \(t_j=t_0+2^j(t-t_0)\)、\(\lambda_j=t_0+c(t_j-t_0)\)，取 \(c>0\) 充分小使 \(R=(2-c)/(1-c)<2^\kappa\)。除 \(b\) 后，各步代价的上极限之和至多
\[
 (R-1)d_*c^{-\kappa}(t-t_0)^{-\kappa}
                    \sum_{j\ge0}(R/2^\kappa)^j .
\]
末端平方和代价为 \(O_t((R/8)^{2k})\)，趋零。故 \(\omega_{\gamma,t}\) 在
\([-d_*(t-t_0)^{-\kappa},C_\kappa d_*(t-t_0)^{-\kappa}]\) 内。下端来自普通首指数。

**把补偿后的量变成有限正测度的整变换。** 设 \(G_\gamma(s,t)=F_\gamma(s,t)/s^2\)。PE31 给
\[
 G_\gamma(s,t)=\int e^{s\xi}\,d\Sigma_t(\xi),\qquad
       \Sigma_t=\int_0^1(1-r)\,(u\mapsto-ru)_\#\omega_{\gamma,t}\,dr.
                                                                    \tag{PE46}
\]
其质量 \(J(t)\le C(t)\) 有界于 \(t\ge a>t_0\)。每个非零外端与像测度 \((u\mapsto-u)_\#\omega_{\gamma,t}\) 的相应外端相同。还需核对复化 \(t\) 时的上端。对固定 \(s>0\) 把 PE31 的每张扭迹改为短时间 \(t\) 的电 Fourier 反演。新常数照 PE4 按秩扣除，故八项变换精确对应。每个短时间正投影的扣常数极限都由有限份 PE31 线性组合给出，绝对值至多 \(C_0 s^2 C(t)\exp(s d_*(t-t_0)^{-\kappa})\)，无穷端趋零。因 PE32 在 \(T_s\) 给首指数 \(o(1)\)，按 §4.2 的二阶导法，这些极限均为正测度的热变换。因此对实 \(s>0\) 与 \(\Re w\ge a>t_0\)，
\[
          |G_\gamma(s,w)|
              \le C_a\exp\{s d_*(\Re w-t_0)^{-\kappa}\}.          \tag{PE47}
\]
为避免取限正则性的循环，可先在正有理 \(s,t\) 同时选取上面的弱极限。短时间的正投影是减常数的凸函数，在每个实紧段外两端和中点已有共同界，因而内段一致有界且等度连续。先以此延到所有实 \(t\)，再在各固定 \(t\) 以 PE46 的唯一性和支撑上端延到所有 \(s\)。较短时间的热积分给式 PE47 的全纯性及所需局部一致上端。

**扇形证明。** 说明 [P29–P33](../physical-pressure115/README.md) 在这里的调整。对 \(\sigma>0,\ \Re w>1/2\) 用
\[
     e^{-2^\kappa d_*s}\,G_\gamma(\sigma^\kappa s,a+\sigma w).
\]
在实 \(s>0\) 上由 PE47 一致有界。实 \(w>1/2\) 时是支撑在同一有界非负区间内、总质量至多 \(C_a\) 的 Laplace 变换。于是 P30 的证明给 \(s\) 的整延拓和每个复紧 \(w\) 段上的 \(C e^{D|s|}\) 型上端，常数不依赖 \(\sigma\)。具体是在 \(v\) 右半平面取关于 \(s\) 的指数平均 \(\int_0^\infty e^{-s/v}(\cdots)\,ds/v\)，在实 \(w\) 处由紧支撑延过 \(v=0\)。在小正 \(v_0\) 展开，复矩形上的系数有 \(C(2/v_0)^j\) 界，实径有 \(C D_0^j\) 界。上下半矩形的两常数原理将前一幂改成 \(C[(2/v_0)^{1-\delta}D_0^\delta]^j\)，内紧段的 \(\delta>0\) 与 \(\sigma,v_0\) 无关。取足够小的 \(v_0\) 即得到过零点的共同圆盘，再以矩除以阶乘恢复整函数。

置 \(p=(1+\kappa)/2\)，\(\Phi(w)=-d_*\sec^{1+\kappa}\Theta\, w^{p-\kappa}\)，取 \(0<\arg w<\Theta\) 的支。则对任意 \(r\ge0\)
\[
       |e^{ir\Phi(w)}G_\gamma(-ir w^p,a+w)|\le C_a .              \tag{PE48}
\]
在实径用 PE46。在上射线 \(w=\rho e^{i\Theta}\) 上，\(-ir w^p=r\rho^p\)，而
\(\Im\Phi(w)=d_*\sec^\kappa\Theta\,\rho^{p-\kappa}\)，恰付 PE47。内点取 \(\sigma=|w|\) 用上段的整函数界，得到对数上端 \(C+D r|w|^{p-\kappa}\)。选 \(\kappa-p<\ell<\pi/\Theta\)，在对数上减去
\(\delta\Re(e^{-i\ell\Theta/2}w^\ell+e^{i\ell\Theta/2}w^{-\ell})\)。内外圆弧均能截断。送 \(\delta\downarrow0\) 得 PE48。

为从此界读回实支撑，在任一固定 \(0<l<x<b_1\) 对
\(H+\varepsilon y+\Phi(y)-y^p\xi\) 的测度作 \(y\in[l,b_1]\) 积分。\(H\) 取足够大使它在 \([l/2,2b_1]\) 非负。在两端实邻域，其支撑上端至多
\[
     L_0=H+2\varepsilon b_1+C_a(l^p+b_1^{p-\kappa})
\]
于充分小 \(l\) 和大 \(b_1\)，因为 \(\Phi\le0\) 且已有粗支撑界。这份积分测度的 Cauchy 变换在下半平面正是 P33 的右边，将 \(F(-irw^2,a+w)\) 换为 \(G_\gamma(-irw^p,a+w)\)。把 \(y\) 积分移至扇形内折线，除端点外由 PE48 多得 \(e^{-\varepsilon r\Im w}\)，故能越过实轴。两端小段用矩级数，实径界 \(C L_0^j\) 与复紧段界 \(C D^j\) 经两常数原理给任意 \(L_1>L_0\) 下足够小端段的 \(C L_1^j\) 界，在模大于 \(L_1\) 时延拓。由实轴上虚部实解析、在右侧充分远恒零和 Poisson 核的正性，积分测度支撑不超过 \(L_0\)。这一步与 P33 一样只对固定 \(r\) 先移内路。各实点的矩连续且局部紧支撑，故实点测度弱连续，结论逐点成立。消去 \(H\)，依次送 \(\varepsilon\downarrow0,\ l\downarrow0,\ b_1\uparrow\infty\)，得
\(\Phi(x)-x^p\xi\le0\) 在 \(\Sigma_{a+x}\) 支撑上成立。再令 \(a\downarrow t_0\) 即得 PE45 第一项。

**还原真实计数。** 给 \(L=L(t)+\delta,\ \delta>0\)。\(U>Lb\) 的平方和由紧性及支撑定理趋零，故其一次和为 \(o(1/b)\)。其余根有
\[
          U^2\le [Lb-a(t)]U+Lb\,a(t)
\]
因为 \(-a(t)\le U\le Lb\)。用 PE26 消去一次和并送 \(\delta\downarrow0\)，即得 PE45 后两式。

### 9.4　三次幂的等号会强迫磁表按常数分配

例如 \(\kappa=3,\ t_0=0\)，\(\sec^4(\pi/4)=4\)。若在某个 \(t>0\) 有
\[
           \lim h_m b\,a(t)L(t)=2C(t),
\]
则 PE45 给 \(K(t)=0\)。因 \(\mathfrak K\ge0\)，全部 \(K\) 恒零。对普通八个投影分别用 PE45，右侧加起来正好等于左侧。故每一份都必须取等。沿 \(H_{2,m}/h_m\to r_2,\ H_{4,m}/h_m\to r_4\) 的共同提取，在该点有
\[
                 A(t)=B(t)=r_2 C(t),\qquad D(t)=r_4 C(t).         \tag{PE49}
\]
首式从 PE5 中性一项得出。再将 PE45 用到静态 \(XY\) 的两份投影，和为 \(A\)，再次取等即得末式。这个等号限制不使用 PE36。§11.1 的等分反向表满足 PE49 的比例，未迫使 \(C\) 消失。

## 10　从一个较小方盒到热秩尺度的任意长宽比

本节给出另一条条件。它与 [第 115 轮 P8–P24](../physical-pressure115/README.md) 的适用范围分开叙述，不将那里的 \(q_m\) 条件当作本节前提。设有 \(L=L_m\ge1\)，\(\ell=\ell_m\to\infty\)，
\[
  L=o(\ell),\qquad \ell^2\le\epsilon^{-1/10^8},\qquad
  \sqrt{h_m}\,a_{L,L}(\tau)=O(1),\quad
  a_{x,y}(z)=z\,{\cal P}_m(\infty,x,y,z).                          \tag{PE50}
\]
例如在固定方盒已有最后一项时可令 \(L=1\)。比较对象为任意三根长边 \(T,x,y\) 满足
\[
       \min(T,x,y)/L\to\infty,\qquad Txy/\sqrt{h_m}\to s>0 .
\]
这里不限它们的乘积在 H1 内。仍固定短边 \(z>\tau\)。对每个秩和短圈类型，有同一提取上的函数 \({\cal J}_{\rho,\eta Z}(s,z)\)，其第二下标只辨零与非零，满足
\[
 \boxed{\quad
 \frac{Z_{m,\eta}(T,x,y,z)-H_{\rho,m}}{h_m}
      \longrightarrow {\cal J}_{\rho,\eta Z}(s,z),\qquad
 \lim_{s\downarrow0}\frac{{\cal J}_{\rho,\eta Z}(s,z)}{s^2}
                            =K_\eta(z).
 \quad}                                                          \tag{PE51}
\]
特别在 PE50 下，三向无限压强 \(p_m(z)={\cal P}_m(\infty,\infty,\infty,z)\) 满足
\[
              0<\liminf_m\sqrt{h_m}\,p_m(z)
                   \le\limsup_m\sqrt{h_m}\,p_m(z)<\infty .         \tag{PE52}
\]
因 P3 逐次去掉 \(\ell\) 给
\(0\le a_{\ell,\ell}(z)-z p_m(z)\le2(L/\ell)^2a_{L,L}(z)\)，而 \(a_{L,L}(z)\le(z/\tau)a_{L,L}(\tau)\)。PE28 给
\(h_m a_{\ell,\ell}(\tau)a_{\ell,\ell}(z)\gtrsim1\)，即 PE52，包括在 \(z=\tau\) 的上、下端（其下端可先用 \(z>\tau\) 和刚才的单调比较）。参考方盒中 \(b_\ell=a_{\ell,\ell}(\tau)\) 可取 \(\sqrt{h_m}b_\ell\to d\in(0,\infty)\)。PE31 在空间 \((\ell,\ell,z)\)、时间 \(s\sqrt{h_m}/\ell^2\) 给归一极限，按每个电投影就是 \(d^{-2}F_\gamma(sd,z)\)。这个收敛在 \(s>0\) 的内紧段上一致，可用 PE31 的积分核和共同尾界。一般扭迹由有限反演给出。还需证明同一极限可在别的长宽比读取。

### 10.1　所有时间方向同时取非负系数

给六条可能的边各取一个 \(0<r_{ij}<1\)，设
\[
      W_{\mathbf r}(\ell_0,\ell_1,\ell_2,\ell_3)
         =\sum_\eta\left(\prod_{i<j} r_{ij}^{\eta_{ij}}\right)Z_{m,\eta}.
\]
沿任一轴 \(i\) 作时间，对应静态图 \(\mu\) 的电反演后，扇区 \(\alpha\) 的系数为
\[
        \left(\prod_{\substack{j<k\\j,k\ne i}} r_{jk}^{\mu_{jk}}\right)
        \prod_{j\ne i}(1+(-1)^{\alpha_j}r_{ij})>0 .               \tag{PE53}
\]
因此可以逐次改换时间方向而保持同向不等式。每条边只取 \(1/3,2/3\) 两个值，六重两点插值即能恢复所有 64 个系数。

考虑三长边 \(u,v,w\)，把 \(u\) 缩成 \(u'\le u\)，把 \(v>L\) 伸成 \(v'=L+(u/u')(v-L)\)，保持 \(w,z\) 不动。设 \(w\ge L,\ \delta=(1-u'/u)L/v\)。以 \(u\) 为时间，在每个投影沿 \(v\) 用 PE25 的上比较。若 \(v_i(v)\) 是此处的未归零谱指数，则
\[
  v_i(v')\le (u/u') v_i(v)+[(u/u')-1]Lw\,a_{L,w}(z).
\]
因为 \(v'-L=(u/u')(v-L)\)，真正的直线斜率精确抵消。故不论 \(u/u'\) 多大，
\[
 \boxed{\quad
  W_{\mathbf r}(u,v,w,z)\le
   e^{\,\delta uvw\, a_{L,w}(z)} W_{\mathbf r}(u',v',w,z),
  \qquad u'v'w=(1-\delta)uvw .
 \quad}                                                          \tag{PE54}
\]
坐标的标签在使用中保留，公式里的 \(u,v,w\) 可按所需位置代入。这里 \(a_{L,w}(z)\le C_z/\sqrt{h_m}\)，所以在目标乘积尺度只付 \(O_{s,z}(\delta)\) 的对数费用。这个比较没有使用 H7 或低窗计数在巨大盒上的延伸。

### 10.2　两次压缩和两次反向伸长

取 \(d_m\le\min(T,x,y,\ell)\)，\(L/d_m\to0\)，例如直接取四者的最小值。对乘积参数 \(s\) 定义参考读数
\[
 W^{(d_m)}_{\mathbf r}(s)
      =W_{\mathbf r}(s\sqrt{h_m}/d_m^2,d_m,d_m,z).
\]
以下暂记 \(s_m=Txy/\sqrt{h_m}\)。先把 \(x\) 缩到 \(d_m\)，再把 \(y\) 缩到 \(d_m\)，两次都把 \(T\) 方向伸长。PE54 给目标的上端，右边是 \(W^{(d_m)}_{\mathbf r}(s_m(1+o(1)))\) 乘 \(e^{o(1)}\)。反向从两边 \(d_m,d_m\) 出发，以第一条长边为时间，将另外两边依次伸为 \(x,y\)。起始时长选为
\[
       T\frac{x-L}{d_m-L}\frac{y-L}{d_m-L}.
\]
这给目标的下端，左边也是 \(W^{(d_m)}_{\mathbf r}(s_m(1+o(1)))\) 乘 \(e^{o(1)}\)。四次比较的相对体积与对数费用均为 \(O_{s,z}(L/d_m)\)。

对原参考盒 \((\ell,\ell)\) 也作同样两种比较。其大时间 \(s\sqrt{h_m}/\ell^2\gg\ell\)，因为 \(h_m\gtrsim\epsilon^{-1}\)。两次乘积改动都是仅依长度的正仿射函数，若对参考参数预先作相反的 \(1+o(1)\) 调整，可以使压缩后的参数恰等于指定的任一 \(s'_m\to s\)。故 \(W^{(d_m)}_{\mathbf r}(s'_m)/h_m\) 与 \(W^{(\ell)}_{\mathbf r}(s)/h_m\) 有同一极限，在此先给 \(H_{\rho,m}/h_m\) 取共同聚点。由目标盒的上下端夹逼和 PE53 的六重插值，每张扭迹均有同一参考极限。

### 10.3　重新删平移，恢复角度公式

以任一长圈为时间，暂将其时长乘小的固定 \(\delta>0\)。按已证的形状结论和参考 PE31，在 \(\delta T,2\delta T,\ldots,5\delta T\) 的无电插入静态正迹减各自常数后除 \(h_m\) 均为 \(O_{s,z}(\delta^2)\)。T6 在此大空间不能直接使用，但
\(T a_m(x,y,z)=Txy\,a_{x,y}(z)\le C_{s,z}\)。因此 PE12 在 \(\delta T\) 可用，全部非平凡平移贡献除 \(h_m\) 后有 \(O_{s,z}(\delta^2)\) 的上极限。延到 \(T\) 至多乘 \(e^{C_{s,z}}\)，再送 \(\delta\downarrow0\)。于是删补偿平移和长轴初等行列操作都只费 \(o(h_m)\)。按 §§3.3–3.4 的四个轨道分组即得 PE51。其小 \(s\) 公式来自参考 PE31。

对 §5.1 同样的角向条件，真实整基变换给
\[
 \lim h_m^{-1}[ Z_{m,\eta}^{\theta}(z;T,x,y)-H_{\rho,m}]
           ={\cal J}_{\rho,\eta d}(s/q,qz).                       \tag{PE55}
\]
此处 \(d=(q,a,b,c)\bmod2\)，三长乘积已经改为 \(s/q\)，故外面没有第二份 \(q^{-2}\)。小 \(s\) 时 PE55 恰恢复 PE20。PE17–PE23 也可保留整个 \(s\) 函数，做法是把 \(C,A,B,D\) 换成四份 \({\cal J}\)，把 \(d^{-2}T_d\mathfrak F\) 统一换成 \(T_d\mathfrak F(s/d)\)。长时间的正系数由 PE31 给，短时间的正热测度由 §9.3 中换到短时间的二阶导法给，此处只用 PE31–32 及 PE25a，不用 PE44。具体对 \(z\ge z_1>\tau\)，每份 \({\cal J}(s/q,qz)\) 绝对值至多 \(C_{s,z_1}q^{-8}\)，因 PE31 的 \(s^2\) 与 \(C(qz)\) 的 \(q^{-6}\) 给出此幂。有限余类反演和绝对收敛遂可原样使用。

**尺度范围。** 若改用 \(\lambda=a_{L,L}(\tau)\) 而不要求 \(\sqrt{h_m}\lambda\) 有界，同一证明在
\[
   (1+h_m\lambda^2)L=o(\ell),\qquad
   (1+h_m\lambda^2)L=o(\min(T,x,y)),\qquad Txy\,\lambda\to s>0     \tag{PE56}
\]
并保持 \(\ell^2\le\epsilon^{-1/10^8}\) 时给 PE51、PE55 的版本，将 \(h_m^{-1}\) 换为 \(\lambda^2\)，同时减去各自 \(H_{\rho,m}\)。核对三个差异。第一，参考 PE31 直接用 \(\lambda\) 代 \(b_\ell\)，因为 \(b_\ell\le\lambda\)、\(\ell^3\lambda\to0\)，且 PE27 的平方和紧性在较宽窗中保留。第二，PE54 中两端扣同一加权常数所多付的绝对费用为 \(O(h_m\lambda^2 L/d_m)\)，由 PE56 消失。第三，PE12 的四阶差杀掉常数，故仍可从小的固定 \(\delta T\) 延到 \(T\)。此版本不宣称 PE52。若较小盒上 \(h_m\lambda^2\) 增长太快，PE56 会没有容许的参考方盒。PE54 的乘法误差不足以直接无条件跨过这一情形。

### 10.4　改用三次余项，去掉 PE56 的热秩因子

可以解除PE56 的热秩限制。保留 \(1\le L=o(\ell),\ \ell^2\le\epsilon^{-1/10^8}\)，改取
\[
 \begin{gathered}
       \lambda\ge a_{L,L}(\tau)>0,\qquad \lambda\ell^3\to0,\qquad
       \min(T,x,y)/L\to\infty,\qquad P=Txy,\quad \lambda P\to s\in[0,\infty).
 \end{gathered}                                                    \tag{PE57}
\]
特别可直接取 \(\lambda=a_{L,L}(\tau)\)，因为 T6 有足够余量。\(h_m\lambda^2\) **无须有界**。在共同提取上，任意这些长宽比均有
\[
 \boxed{
 \begin{cases}
  P^{-2}[Z_{m,\eta}(T,x,y,z)-H_{\rho,m}]\to K_\eta(z),&s=0,\\[2mm]
  \lambda^2[Z_{m,\eta}(T,x,y,z)-H_{\rho,m}]
                           \to {\cal F}_{\rho,\eta Z}(s,z),&s>0 .
 \end{cases}}                                                     \tag{PE58}
\]
\({\cal F}(s,z)/s^2\) 在 \(s\downarrow0\) 仍给 \(K_\eta(z)\)，PE55 用 \({\cal F}\) 并改用 \(\lambda^2\) 归一后照用。此处 \(z>\tau\)，一切固定乘法常数都允许。PE57 将 H1 的三长乘积上限推到 \(O(1/\lambda)\)，付出的是三条边都要比测量 \(\lambda\) 的较小盒长。下面不借用 PE56 的结论。

**先有大盒上的二次上端。** 设三条长边均不小于 \(L\)，乘积 \(P\lambda\le M\)，短边 \(z>\tau\) 固定。则 PE6 的两项此时有 \(O_{z,\tau,M}(P^2)\) 上端，常数与长宽比和 \(h_m\lambda^2\) 无关。起点取三边均在 \([L,4L]\) 内，PE6 适用。每次只伸一条边，从 \(L,2L,3L\) 读出初值、割线和正二阶差，再同 §2.1 延伸。此时另外两长边 \(v,w\ge L\)，故所付指数至多
\[
             P a_{v,w}(z)\le P a_{L,L}(z)\le (z/\tau)M .
\]
起始端和最终固定倍率差所需的 \(M\) 可取固定大倍数。若需全部三长时间的曲率界，在相应时间最终已远大于 \(L\) 时作固定比例的中心差即可。整个过程只伸三轴，每轴一次。

### 10.5　大空间上的紧二阶和

固定 \(x,y\gg L\)，这里和本节以下的 \(\gg L\) 表示**比值趋于无穷**。设 \(V=xy,\ \lambda V L\to0\)。取任意辅助时间 \(d\gg L,\ dV\lambda\to0\)。空间上按 §6 取投影 \(\gamma\)，以 \(I_d=\{v_i\le1/d\}\)，\(U_i=v_i/V\) 记。则
\[
 \begin{split}
   \# I_d&=N_\gamma+O((dV)^2),\quad
   \sum_{I_d}U_i=O(dV),\quad \sum_{I_d}U_i^2=O(1),\\
   \sum_{v_i>1/d}e^{-dv_i}&=O((dV)^2),\qquad
   \omega_d=\sum_{I_d}U_i^2\delta_{U_i/\lambda}
                        \ \text{一致紧}.                         \tag{PE59}
 \end{split}
\]
这里 \(N_\gamma\) 为 PE5 的常数。起点 \(d\) 上的新二次上端给 \(\sum(dv_i)^2e^{-dv_i}=O((dV)^2)\)，负端 \(d v_i\ge-O(dV\lambda)\)。高端热权和带一次幂的热权直接由此支付。投影一阶导用固定倍率割线。小窗计数用 \((1+dv_i)e^{-dv_i}\)，平方和由 \(e^{-dv_i}\ge e^{-1}\) 得到。这些给出全部数量上端。

为证紧性，取固定二次幂 \(r\)，在 \(z\to rz\) 用 PE25。因 \(a_{x,y}(\tau)\le\lambda\)，在 \(U_i>C_{\tau,z} r\lambda\) 上，末端 \(U_i'\ge U_i/(2R_*)\)，且 \(v_i'\le C_{\tau,z}r/d\)，用 PE25a 和 \(dV\lambda=o(1)\)。末端把时间取成 \(d/r\)，再把单位放大 \(r\) 倍。于是新短边为 \(z\)，三长为 \(d/r^2,x/r,y/r\)，新基准取 \(L'/r\)，其中 \(L'=\max(L,r)\)。在新基准原层的起始盒仍在 PE6 范围。新层两长压强为 \(r^3a_{L',L'}(rz)\le C_{r,z}\lambda\)，乘新三长积 \(dV/r^4\) 趋零。故上段的二次上端可用共同的 \(M=1\)，起始层依赖固定 \(r\)，上端常数不随 \(r\) 增加。因 \((d/r)v_i'\) 在所计正端有共同上端，
\[
     \sum (r v_i')^2\lesssim (V/r^2)^2,\qquad
     \limsup_m\sum_{I_d:\ U_i>C_{\tau,z}r\lambda}U_i^2
                         \lesssim_{\tau,z} r^{-4}.                \tag{PE60}
\]
负端 \(U_i/\lambda\ge-z/\tau\)，故紧性成立。两个允许的辅助时间 \(d,d'\) 若给出不同截点，差异只在 \(U_i/\lambda\ge1/(\lambda V\max(d,d'))\to\infty\)，故平方和之差趋零。

### 10.6　先识别二次系数，允许高度不等的三长边

若 \(T,x,y\gg L,\ \lambda Txy\to0\)，取 \(L\ll d\ll T\)，两端都表示比值严格分离。由 PE59–60，
\[
         \frac{\Phi_\gamma(T;x,y,z)-N_\gamma}{(Txy)^2}
                         =\tfrac12\sum_{I_d}U_i^2+o(1).          \tag{PE61}
\]
高端及计数误差是 \(O((d/T)^2)\)，一次项是 \(O(d/T)\)。余下核为 \((e^{-w}-1+w)/w^2\)，取 \(w=(\lambda Txy)(U_i/\lambda)\)。其负端满足 \(w\ge-o(1)\)，故用紧性先截到有限 \(U_i/\lambda\) 再取极限即可。对电反演后的每张图，PE61 说明左边对许可的长时间 \(T\) 的取法只差 \(o(1)\)，常数项始终为同一个 \(H_{\rho,m}\)。

依次把三个长圈各当一次时间，将三条边各缩到 \(d_*\)，选 \(L\ll d_*\le\min(T,x,y,\ell)\)。每一步都在 PE61 的范围。因时间标签只是改读同一图，短圈所在的根空间类别不变。最后 \((d_*,d_*,d_*)\) 可用 PE10。若三长积暂超 H1 的展示上端，此处只需每对长空间积 \(d_*^2\le\epsilon^{-1/10^8}\)，三长积 \(d_*^3\) 满足 H7、H15 和 H48 的辅助范围，正如 §6.2 的检查。这样得到 PE58 的 \(s=0\) 式。特别是对所有 \(x,y\gg L,\ \lambda V L\to0\)，先附加任一 \(L\ll T_0\ll1/(\lambda V)\)，再由 PE61 及八项反演，有
\[
               \tfrac12\sum_{I_d} U_i^2=J_\gamma(z)+o(1)
\]
对每个 PE59 的许可截点都成立，其中 \(J_\gamma\) 为 §6 的同一个投影二阶系数。

### 10.7　按序比较三次余项

在 PE54 的一次伸缩中，假设原、新三长均满足 PE57 的比值条件，\(s_m=\lambda uvw\to s>0\)。记 \(s'_m=\lambda u'v'w=(1-\delta)s_m\to s\)。以 \(u\) 轴的同一正投影作时间，逐根写
\[
       q_i=u\,v_i(v,w,z),\qquad q'_i=u'\,v_i(v',w,z).
\]
上下两端的 \(q\) 都有固定下界。PE54 之前的逐根比较给
\[
        q_i'\le q_i+\delta\, uvw\,a_{L,w}(z)
                         \le q_i+O_{s,z,\tau}(\delta).            \tag{PE62}
\]
取 \(L\ll d\ll\min(u,u')\)，各自按 PE59 截到 \(1/d\)，只在两个截点的较小编号范围内比较。删去的编号数乘 \(\lambda^2\) 由 PE59 至多
\(O((s_m d/u)^2+(s_m'd/u')^2)=o(1)\)。
删去的 \(\lambda^2\sum q_i^2\) 亦是 \(o(1)\)，因为在有界 \(q_i\) 窗内用计数即可，窗外用 PE60 的紧性。这也说明两端共同编号上
\(\lambda^2\sum q_i^2,\lambda^2\sum(q_i')^2\)
都趋于 \(2s^2J_\gamma(z)\)。

关键的标量函数为
\[
     g(q)=e^{-q}-1+q-\tfrac12 q^2,\qquad
     g'(q)=-(e^{-q}-1+q)\le0,\qquad |g'(q)|\le Cq^2
\]
于有固定下界的整个半轴。若 \(q_i'\le q_i\)，直接有 \(g(q_i')\ge g(q_i)\)。否则由 PE62，\(g(q_i')\ge g(q_i)-C\delta(q_i^2+(q_i')^2)\)。将它乘 \(\lambda^2\) 求和，全部误差为 \(o(1)\)。各端有
\[
  \lambda^2[\Phi_\gamma(u;v,w,z)-N_\gamma]
       =s_m^2 J_\gamma(z)+\lambda^2\sum g(q_i)+o(1).              \tag{PE63}
\]
确实在完整小窗中，常数、一次项和高端热权分别由 PE59 付 \(o(1)\)，二次项已识别。改共同编号时只需 \(|g(q)|\le C q^2\)，故没有按总热秩放大误差。于是
\[
  \lambda^2[\Phi_\gamma(u;v,w,z)-N_\gamma]\le
   \lambda^2[\Phi_\gamma(u';v',w,z)-N_\gamma]+o(1).                \tag{PE64}
\]
这一步是先用极小体积参数识别两端二阶和，随后比较整个指数函数。若只从 PE54 的乘法式开始，常数项 \(h_m\) 已经被乘上 \(e^{O(\delta)}\)，便无法得到 PE64。

### 10.8　完成形状比较与压力主项消失时的结果

将 PE64 按 PE53 的正系数相加，每次减去的常数都是
\(\sum_\eta(\prod r_{ij}^{\eta_{ij}})H_{\operatorname{rank}\eta,m}\)，不依赖时间方向。故 §10.2 的两次压缩和两次反向伸长给出加性 \(o(1)\) 的夹逼。参考 \((\ell,\ell)\) 上用 PE59、PE60 和 PE31 同一个积分核，归一改成 \(\lambda\)，常数及一次项仍为 \(o(1)\)。先对 \(s,z\) 在稠密集共同提取，实 \(s\) 的紧段连续性由核及紧性给出。改到短时间 \(z\) 的正投影后用实凸性恢复其余实 \(z\)。六重插值恢复全部 \(\eta\)，再按 §10.3 的小 \(\delta\) 证明删除长时间平移。该步只需要 \(T a_m(x,y,z)\le(z/\tau)P\lambda=O(1)\) 及参考二次小 \(s\) 式。于是 PE58 的 \(s>0\) 式及 PE55 的对应版本成立。

进一步，若固定 \(z>\tau\) 的每个稍短 \(t\in(\tau,z)\) 满足 \(p_m(t)/\lambda\to0\)，则
\[
               {\cal F}_{\rho,\eta Z}(s,z)=s^2 K_\eta(z)
                         \qquad\text{全部固定 }s>0 .              \tag{PE65}
\]
确实参考方盒的 \(a_{\ell,\ell}(t)/\lambda\to0\)，用 PE52 前的逐轴差上端即可。参考 PE27 以该 \(t\) 作左端，先给任一固定的大 \(r\) 与之对应的 \(O(r^{-4})\) 尾，再送 \(r\to\infty\)。于是按 \(U_i(z)/\lambda\) 记录的平方和全部集中到零，PE31 的核仅留 \(s^2/2\)。这个纯二次结果允许真实首指数由极少副本实现，未排除 \(h_m\lambda^2\to\infty\)。若 \(h_m\lambda^2=O(1)\)，零点质量则不能来自该窗，因为 \(|U_i|\le\varepsilon_0\lambda\) 的平方和至多 \(O(\varepsilon_0^2)\)。这与 PE52 的方向相符。

### 10.9　两分量实位移的带补偿极限

可以接近 §8 的额外条件。本节至 §10.17 取 \(\lambda_m\downarrow0\)，使每个固定 \(t>0\) 均有
\[
           a_{1,1}(t)=O_t(\lambda_m).                            \tag{PE66}
\]
单调趋零可改为沿提取趋零。于是每个固定短边紧段上，PE57 可用 \(L=1\) 及 \(\lambda_m\) 的一个固定倍数。为简洁以下略去下标。固定普通谱，取 \(\mathbf r=(r_1,r_2)\) 实际位移。只在本小节所选的慢列 \(x,y\to\infty\) 上，令 \(V=xy,\ T=s/(\lambda V)\)。把 \(t\) 作时间，在空间 \(T,x,y\) 中分别平移 \(0,r_1,r_2\)，所得普通扭迹记为 \(\widetilde Z_m(T,x,y,t;\mathbf r)\)。有同一提取及同一对慢列，对所有 \(s,t>0,\ \mathbf r\in\mathbb Q^2\) 满足
\[
 \boxed{\begin{split}
 B_{\mathbf r}(s,t)
   &=\lim_m\lambda^2[\widetilde Z_m(T,x,y,t;\mathbf r)-h_m]
    =\int \frac{e^{-su}-1+su}{u^2}\,d\omega_{\mathbf r,t}(u),\\
 \omega_{\mathbf r,t}(\mathbb R)
   &= 2\frac{t^2}{R^2}C_G(R),
       \qquad R=(t^2+r_1^2+r_2^2)^{1/2}.
 \end{split}}                                                     \tag{PE67}
\]
\(\omega_{\mathbf r,t}\) 为正测度。这个结论保留了全部固定的 \(s\)，只将**二次系数**确认为欧氏半径公式。

**取限顺序。** 在已取好的 \(G\) 上用 [D36–40](../../2026-12-14/physical-double109/THREE.md)，三长圈按 \(D,x,y\) 的顺序逐次趋于无穷，其中最快的 \(D\) 无位移。按有限精度先选大整数 \(y\)，再选远大于 \(y\) 的整数 \(x\)，最后选远大于 \(x\) 的 \(D\)。可规定 \(x/y\) 被任意预定的有限组整数整除，并对每个给定的正有理倍数 \(c\)，把 \(x\) 换成 \(cx\) 后也达到同样精度。后者在每步只需有限个 \(c\)，按对角列纳入。对正有理 \(t\) 和有理 \(\mathbf r\) 作对角列。每次选好这批**固定**形状后，才从原物理层 \(m\) 读回。可使所有 \(D,x,y\) 增长足够慢，\(Dxy\) 仍在 H1，\(\lambda Dxy\to0\)。故这同一列有
\[
   \frac{\widetilde Z_m(D,x,y,t;\mathbf r)-h_m}{(Dxy)^2}
                   \longrightarrow \frac{t^2}{R^2} C_G(R).
\]
此处未把 D36 用到 \(T=s/(\lambda V)\) 的大时间上。

**用倾斜空间的实际正谱。** 改以未带位移的 \(T\) 轴切开。[第 107 轮 (17)–(19)](../../2026-12-14/physical-mark107/README.md) 给倾斜空间
\((t,r_1,r_2),(0,x,0),(0,0,y)\) 的实际正整数谱。它以同形状普通谱的首指数为上端，因为在时间 \(t\) 的读法有 \(\widetilde Z_m\le Z_m\)，可送 \(T\to\infty\)。变动 \(t\) 时保持 \(\mathbf r,x,y\) 固定，时间 \(t\) 的读法还是同一酉平移闭合。因此在 \(\Re t>\tau\) 整个半平面，PE25 所用的模上端仍由普通迹支付，按序两向比较原样成立。

取 \(1\ll d\ll D\)，在 \(T=d\) 附近用 PE6、PE12 估计倾斜迹减 \(h_m\)。确实以 \(t\) 作时间，普通首指数乘 \(t\) 为 \(o(1)\)，删这两道平移只费 \(O_t((dV)^2)\)。在 \(d\) 的固定倍数取点即有同一上端。改回 \(d\) 作时间，PE59–61 遂适用于该倾斜谱，计数基准为 \(h_m\)。紧性证明时在固定倍长 \(jt\) 的末端仍用相同平移，换单位后它的角度不变，PE12 的常数与角度无关。因 \(x,y,d\) 慢增，末端的所有辅助盒也在 PE6 的范围。对照 \(D\) 时长，PE61 识别全部二阶和，继而在 \(T=s/(\lambda V)\) 用 PE63 的完整核，得到 PE67。

**短时间的正性与复上端。** 以 \(t\) 作时间，普通首指数由 PE25a、PE32 趋零，取 \(\tau<t\) 及 PE66 即可。按 §4.2 取乘 \(\lambda^2 v_i^2\) 的测度。保留位移时的带相位测度由无位移测度支配。实 \(t\) 紧段上的普通界由 PE58 得到。对每个有理位移，稠密集上的已知有界值与这个二阶导界给内紧段上的局部一致收敛，故可延至全部实 \(t>0\)。各固定 \(t\) 上，先取 \(\omega_{\mathbf r,t}\) 的任一弱聚点。PE67 的核在 \(s>0\) 的正紧段上一致有界且等度连续，二次求导后由热变换唯一性定出 \(\omega\)。对所需的质量，亦可先用固定左端 \(\tau\)、固定 \(j\) 的 PE60，在内紧段对 \(t\) 一致地送 \(s\downarrow0\)，再送 \(j\to\infty\)。这就从有理 \(t\) 恢复其实 \(t\) 公式。

在无穷端，普通的 \(a_{x,y}(t)/\lambda\) 上极限至多 \(C_\tau/t\)，由 PE25a、PE32 和 PE66。因此 PE67 给 \(B_{\mathbf r}(s,t)\to0\) 于 \(t\to\infty\)。从无穷端积分两次得
\[
    B_{\mathbf r}(s,t)=\int_{E>0}e^{-tE}d\nu_{s,\mathbf r}(E),
      \qquad |\nu_{s,\mathbf r}|\le\nu_{s,0},\quad \nu_{s,0}\ge0. \tag{PE68}
\]
支配含义为全变差测度序。它给出带位移的 \(B/s^2\) 所需的 PE47 复上端。

### 10.10　用同一倾斜谱读两次首指数

若还满足
\[
            \limsup_m t p_m(t)/\lambda\le k t^{-3}
                      \qquad(t>0,\ k>0),
\]
则 PE67 的正测度有
\[
 \boxed{\quad
       \operatorname{supp}\omega_{\mathbf r,t}
             \subset [-k t/M^4,4k t/M^4],
          \qquad M=\max(t,|r_1|).
 \quad}                                                          \tag{PE69}
\]
先以 \(M=t\) 检查。PE52 前的逐轴比较在矩形慢列 \(x,y\) 的误差至多
\((x^{-2}+y^{-2})a_{1,1}(t)=o(\lambda)\)，故实际倾斜谱的下端满足所需界。§9.3 用 PE25 取得粗支撑，PE46–48 用 PE68 的复上端，给出另一侧的 4。这里的归一 \(\lambda\) 可替代 \(b\)，因为只用 \(a(t)/\lambda\) 的上端和 \(Q/\lambda\to0\)。

若 \(r_1\ne0\)，先反射使 \(r_1>0\)。慢列保证 \(q=x/r_1\) 及 \(q r_2/y\) 最终均为整数。将 \(q\) 倍第一列减去第二列，再减 \((q r_2/y)\) 倍第三列，得 \((qt,0,0)\)。保留第一、第三列，换掉第二列的系数为 \(-1\)，故是同一原格。交换前两条坐标轴，新短边为 \(r_1\)，位移为 \(t,r_2\)，新长边为 \(x'=qt,y\)，\(T\) 未变。原倾斜谱逐根相同，故
\[
     U_{\rm old}=\frac{t}{r_1}U_{\rm new}.
\]
对有理 \(t\)，新形状也在慢列上。这是因为 \(x'/x=t/r_1\) 是预先允许的固定有理倍数，可在该列上对所有新短边及有理位移同时用 PE67、PE68。将 \(M=t\) 的证明用于新读法，再乘 \(t/r_1\) 即给 PE69。对实 \(t\) 从有理点取极限，用 PE67 的核和紧性即可。这里 \(x\) 在 D36 中先于 \(y\) 趋于无穷，额外的整除条件只给第一位。没有同时把 \(|r_2|\) 放入 \(M\)。

### 10.11　三次幂取等时的实位移与二阶动量

在 PE66、PE69 取 \(\lambda=h_m^{-1/2}\)，并假定
\[
           C_G(t)=2k^2t^{-6}\qquad(t>0).
\]
这是 P40 取等所需的常数。令 \(\mathcal B=1+B_{\mathbf r}(s,t)\)，
\(H=(M/R)^8\in(0,1]\)，\(X=sk t/M^4\)。则有一份依赖 \(t,\mathbf r\)、与 \(s\) 无关的概率律，使
\[
      \mathcal B(s,t,\mathbf r)=\mathbb E e^{X Y},\quad
      -4\le Y\le1,\quad \mathbb EY=0,\quad
      \mathbb E Y^2=4H.                                          \tag{PE70}
\]
确实在 PE59 的倾斜小窗按 \(h_m^{-1}\) 取经验测度。窗内副本数除 \(h_m\) 后趋一，一次和除 \(h_m\lambda\) 后趋零，二次矩的尾由 PE60 支付。取 \(Y=-M^4 U/(k t\lambda)\)，PE67、PE69 给 PE70，零点质量按总质量一补足。

从而
\[
 \boxed{\quad
  \frac{H e^{-4X}+4 e^{HX}}{4+H}
        \le\mathcal B(s,t,\mathbf r)
        \le\frac{4H e^X+e^{-4HX}}{1+4H}.
 \quad}                                                          \tag{PE71}
\]
用在 \(-4,H,H\) 三点的二次 Hermite 插值，误差符号由 \((Y+4)(Y-H)^2\) 给出，故下端可用同均值方差、支撑在 \(-4,H\) 的两点律。上端用 \(1,-4H,-4H\)，误差符号由 \((Y-1)(Y+4H)^2\) 给出。两端在零位移相同，恰为 \((4e^X+e^{-4X})/5\)。

**同时读能量与两个真实动量。** 对每个固定 \(s>0\) 有一份非负联合测度满足
\[
     \mathcal B(s,t,\mathbf r)
          =\int e^{-tE+i\mathbf p\cdot\mathbf r}
                   \,d\Lambda_s(E,\mathbf p),\quad
       E\ge0,\quad\mathbf p\in\mathbb R^2 .                       \tag{PE72}
\]
这是有理位移读数的连续延拓。证明中不从只测有理位移推断原列的实动量紧性。固定 \(t_0>0\)，时间 \(t\) 的原正谱按 \(h_m^{-1}\) 归一。能量有 \(o(1)\) 的负端，时间 \(t_0/2\) 的上端给加权右尾紧性。对所有有理 \(\mathbf r\) 提取带相位的能量测度，极限由全体实 \(t\) 的式 PE68 唯一确定，为 \(\delta_0+\nu_{s,\mathbf r}\)。有限层相位为 \(e^{i\mathbf p\cdot\mathbf r}\)，其中 \(\mathbf p=2\pi(n_x/x,n_y/y)\)。故
\[
    (\sigma,\mathbf r)\longmapsto
     \int e^{-(t_0-i\sigma)E}\,d(\delta_0+\nu_{s,\mathbf r})(E)
\]
在 \(\mathbb R\times\mathbb Q^2\) 上正定。由 PE71 夹逼，\(\sigma=0\) 时它在原点连续。用无位移能量测度支配 \(\sigma\) 的改动，又有联合连续性于原点。正定核的 Cauchy 不等式给一致连续延拓至 \(\mathbb R^3\)。由 Bochner 定理得到有限正测度，其能量边缘由 \(\sigma\) 轴上的变换唯一确定。除去 \(e^{-t_0E}\) 即得 PE72 于全部 \(t>0\)。由连续性和 PE70 的紧支撑，PE70–71 亦逐点延伸至任意实 \(\mathbf r\)。

特别地，对任一单位向量 \(v\in\mathbb R^2\)，以 \(X=sk/t^3\) 记零点参数，有
\[
 \boxed{\quad
  \frac{8}{25t^2}\big[4e^X-(4+20X)e^{-4X}\big]
    \ \le\ \int (v\cdot\mathbf p)^2 e^{-tE}\,d\Lambda_s
    \ \le\ \frac{8}{25t^2}\big[4e^{-4X}+(20X-4)e^X\big] .
 \quad}                                                          \tag{PE73}
\]
在 \(\mathbf r=\rho v,\ \rho\to0\) 有 \(M=t,\ 1-H=4\rho^2/t^2+O(\rho^4)\)。以 PE71 的上、下端分别控制 \(\mathcal B(0)-\mathcal B(\rho v)\)，此处只把位移写出。乘 \(2/\rho^2\) 后，先用 Fatou 及有限上端得二阶矩存在，随后用支配收敛得两向界。PE73 的中项作为 \(t\) 的函数还必须完全单调。

PE70–73 只用两分量实位移。只要 PE66 及取等条件成立，就得到这组区间，无须 PE36。它们没有断言 PE36 的四阶导数关系，也未把三种方向的二阶和混合四阶导数放在同一份三维动量谱上。因而 PE37 仍属于条件检验。

### 10.12　移动空间的实动量紧性，固定能窗就够

还能将上段三个坐标对放在**同一只物理盒**。先记录一个可单独使用的动量界。假定 PE66，三长空间 \(X,Y,Z\to\infty\)，
\(P=XYZ,\ \lambda P=O(1)\)，欲检轴 \(X\) 满足 \(P\le X^b\)，其中 \(b\) 为任意固定常数。以 \(t>0\) 作时间，\(n_i\) 记 \(X\) 轴的整数标记。则对 \(A>0\) 固定，
\[
 \begin{split}
      v_i\le A&\ \Longrightarrow\ |n_i|\le C_A X P^4,\\
      \sum_{v_i\le A}e^{-t v_i}\min(1,n_i^2/X^4)&\le C_t P^2/X^2
                       \qquad\text{于充分大的层},                  \tag{PE74}\\
      \lim_{B\to\infty}\limsup_m P^{-2}
                 \sum_{|n_i|>BX}e^{-t v_i}&=0.                    \tag{PE75}
 \end{split}
\]
阈层可依赖 \(A,b\)，第二行的常数允许依赖 \(b\)。不要求原层任意高能窗有一致幂矩。下面把 [W5–7](../../2026-12-14/physical-winding108/README.md) 的积分与 [W31](../../2026-12-14/physical-winding108/MOMENTS.md) 的分母平均改成只在正紧时长工作的估计。

**原、斜轴的实上端。** 在 \(X\) 的任何固定紧倍率、\(t\) 的正紧段上，PE57–58 给 \(|Z-h_m|\lesssim P^2\)。这里和下文可将 \(\lambda\) 乘固定常数，PE66 足以在所用紧段保证 PE57。取 \(V=XY\)，对 \(Z\) 用 PE32 和 PE25a 得
\[
       0\le a_m(X,Y,Z)
             \lesssim P\lambda\big(Z^{-2}+X^{-2}+Y^{-2}\big)=o(1).
\]
PE12 给全部非零平移热权 \(O(P^2)\)。在 \(u=t+x,\ v=x-t\) 的 [第二套正谱](../../2026-12-13/physical-shift87/SECOND.md) 中，斜空间 \(W\asymp X\)，斜时间 \(U\) 在固定正紧段。用 \(W/U\) 为整数的节点，斜无缝迹 \(D(U,W)\) 等于原轴时长 \(U/2\)、空间边 \(W\) 上的一道平移。先用相邻节点沿 \(U\) 凸插值取上端，再用约 \(U/4,U/2\) 的两节点外推取下端，得 \(|D-h_m|\lesssim P^2\)。中心二阶差控制斜二阶和。[第 106 轮 §7 的斜表三角比较](../../2026-12-14/physical-additive106/README.md) 控制斜非零标记热权，因为
\(D(U)-D(3U/2)^2/D(2U)\le D(U)-2D(3U/2)+D(2U)\)。
还可取 **\(U/W\)** 为整数，交换斜轴再去缝，得 \(D(U,W)\le Z(U;W/2,Y,Z)\)。对固定层沿这些整数倍送 \(U\to\infty\)，斜首指数至多 \(a_m(W/2,Y,Z)=o(1)\)。因此 SECOND (9) 中可取 \(M=2\)，每条保标记实支有 \(|\Lambda_i'(W)|\lesssim(2-\Lambda_i(W))/X\)。

**单根粗界。** 取 \(X\le q\le2X\) 的整数，\(T=X/q\)，\(0\le w\le1/4\)。[真实斜切 (12)](../../2026-12-13/physical-shift87/CHIRP.md) 给
\[
 Z^{-w/q}(T(1+w);X,Y,Z)
   =D^{\,1/(2q(1+w))-1/q}(T,2X(1+w)).
\]
两端先减 \(h_m\) 并移走原轴 \(n=0\) 的部分，再乘 \(e^{-T(1+w)a_m(X,Y,Z)}\)。原、斜的零标记部分扣 \(h_m\) 后分别有 \(O(P^2)\) 的起点和总变差上端。确实普通部分用两侧割线，非零标记热和在稍短稍长时间已有上端。在斜轴上另用刚证的 \(\Lambda_i'\) 界。斜非零标记全部振幅的起点绝对值与总变差之和也是 \(O(P^2)\)。以 \((1-4w)e^{2\pi i n w/q}\) 积分取实部。原轴每一项非负，由三角权乘归零指数为半轴上的非增凸函数。目标根留 \(w\le1/8\) 得 \(c_A>0\)。斜端相位为
\(nw/q+j[1/(2q(1+w))-1/q]\)。
在 \(|j|<|n|\) 时一阶导数单调且模至少 \(|n|/(2q)\)。其余用二阶导数模至少 \(c|n|/q\)，同 W6 的分段积分。每个子段上的积分模均为 \(O(\sqrt{q/|n|})\)。所以 \(c_A\lesssim P^2\sqrt{X/|n|}\)。这给 PE74 首行，\(n=0\) 自明。

**平均前的每个分母。** 取 \(Q=\lceil C_t X\rceil\)，\(C_t\) 足够大。对 \(Q\le q\le2Q\)，用 W7 的三个真实节点
\[
  t_l=X/(q+l),\quad x_l=X(1-l/q),\quad
  \theta_l=-l/(q^2-l^2),\quad U_l=X(q-l)/(q(q+l)),\qquad l=0,\pm1 .
\]
都有 \(Z^{\theta_l}(t_l;x_l,Y,Z)=D^{-1/(2q)}(U_l,2X)\)。两个 \(l=\pm1\) 的去缝亏量之和为 \(O_t(P^2/X^2)\)。具体地，斜端同角度的一、二阶时间导数由上述非零标记热和、二阶和及普通割线支付。原轴无缝的 \(Z-h_m\) 以 \(t,x/X\) 为变量，一、二阶导数包括混合项为 \(O_t(P^2)\)。对每个变量单独用正谱，实二阶导数由中心差支付，复二阶导数模由实部处支付。积分两次得到每一变量在固定复邻域的 \(O_t(P^2)\) 上端。两变量实矩形上的张量 Chebyshev 系数因而至多 \(C P^2\min(e^{-ci},e^{-cj})\)，可求混合导。由节点的对称一次改变量相消到 \(O(X^{-2})\)，两端的二阶余项均已支付。

只留 \(l=1\)，将空间从 \(x_1\) 读回 \(X\)。[第 107 轮保标记比较](../../2026-12-14/physical-mark107/README.md) 的幂和证明可用 \(X/2\) 作 PE25 左端，时间谱按所指定的整数标记比较。或者直接沿保标记实支使用上段的半圆法，半径取 \(cX\)，\(M=2\)。这给 \(v_i(x_1)\le v_i(X)+O((2+v_i(X))/q)\)。因 \(t_1<t/2\)，可用 \(e^{-t v_i(X)}\lesssim_t e^{-t_1 v_i(x_1)}\)。所以
\[
    \sum_i e^{-t v_i}
       [1-\cos(2\pi n_i/(q^2-1))]\lesssim_t P^2/X^2 .             \tag{PE76}
\]

**在有限粗幂内消除混叠。** 对每个固定 \(D_0\) 及 \(|n|\le Q^{D_0}\)，PE76 方括号在该段整数 \(q\) 上的均值至少为
\(c_{D_0}\min(1,n^2/Q^4)\)。在 \(|n|/Q^2=N\le1/4\) 用余弦二阶下端。在 \(1/4\le N\le Q^{1/2}\) 用 \(q/Q\in[1,2]\) 的积分，导数模与 \(N\) 同阶，故平均有正常数下端，网格误差为 \(O((1+N)/Q)\)。其余用 W31，核对任意有限 \(D_0\) 时只需把差分次数加大。取 \(d\ge2,\ Q^{d-3/2}\le N\le Q^{d-1/2}\)，并可令 \(d\le D_0+2\)。相位的 \(d\) 阶导数同号，模与 \(N/Q^d\) 同阶。连续做 \(d-2\) 次正步长差分，每步至多 \(Q^{1/(16(D_0+2))}\)，二阶导数的量级在 \(Q^{-3/2}\) 至 \(Q^{-7/16}\) 内。用 W31 的二阶和估计再逐次 Cauchy 返回，平均复相位为 \(o_{D_0}(1)\)。现在 \(D_0\) 只需大于 \(1+4b\)，故 PE74 首行足以覆盖 \(v_i\le A\)。对 PE76 平均即得第二行。最后在 \(v_i>A\) 的非零标记上用 \(t/2\) 的热权付 \(O_t(P^2e^{-tA/2})\)。先送 \(B\to\infty\) 再送 \(A\to\infty\)，PE75 成立。

**极限的高阶矩也可保留。** 对每个固定整数 \(j\ge1\) 有
\[
       P^{-2}\sum_i e^{-t v_i}
                \min\{(|n_i|/X)^{2j},X^{2j}\}\lesssim_{t,j,b}1 .  \tag{PE77}
\]
这里保留了截断，不能在原层直接删去。给出从 [W26–32](../../2026-12-14/physical-winding108/MOMENTS.md) 到本式的细节。在 PE76 的节点中改用 \(-j\le l\le j\)，把 \(X\) 换成 \(aX,\ a\in[1/2,2]\)，权为 W26 的 \(\psi(a)^{2j}\)。对固定斜缝，时间的二阶至 \(2j\) 阶导数均由正二阶和及稍短、稍长时间界支付，故 W26 的右端为 \(C_{t,j}P^2Q^{-2j}\)。对每个节点先扣 \(h_m\)，再乘 \(e^{-2t_l}\)，仍有此差分界，因为乘子与 \(t_l,U_l\) 都是 \(l/q\) 的光滑函数，固定阶导数一致有界。变元 \(a'=a(1-l/q)\) 后，普通无缝扣常数及非零标记无缝部分同样满足此界，正如 W27 前的求导。于是 W27 的能量可直接取 \(E=v_i(a'X)+2>0\)，权、相位与该式一致。

取 \(Q=\lceil C_{t,j}X\rceil\)。由 W28 的证明及上面延长差分次数的核对，任意固定 \(D_0\) 均有其标量下端于 \(|n_i|\le Q^{D_0}\)，其余仅留粗负端。对 \(v_i(a'X)>A_m=C'_{t,j}\log X\) 的非零标记，粗负端由一个固定短时间上端付 \(O_{t,j}(P^2Q^{-2j})\)，取 \(C'_{t,j}\) 足够大即可。其余标记数值仍是固定幂，因为 PE74 首行证明中的单根下端可取 \(c e^{-C A_m}\)，故可再选足够大的固定 \(D_0\)。W28 中的负余项求和由固定短时间非零热权支付。主项沿 \(a'\in[1/2,2]\) 的标记实支作比较，半圆法给
\(v_i(a'X)+2\le C(v_i(X)+2)\)。
令 \(C_{t,j}\) 足够大，主项热权下控 \(c_t e^{-t v_i(X)}\)。补回 \(|n_i|>Q^{D_0}\) 的主项也由上述高端支付。故
\(\sum_i e^{-t v_i(X)}\min\{1,(|n_i|/Q^2)^{2j}\}\lesssim P^2Q^{-2j}\)，即 PE77。没有从这一截断版推出原层未截断的高阶热矩。

### 10.13　分开增长的几根长轴上，实现小参数位移公式

在 PE74 的形状中先令 \(\lambda P\to0\)。为明确范围，三根长度都是某个 \(N\to\infty\) 的固定正幂乘正紧倍率。位移只有一根非零时不加幂次关系。若同时指定两根，则要求两根幂次不同。若指定三根，要求居中幂次大于最小值且最大幂次大于另两者之和。位移取固定实数，允许每个分量再加 \(o(1)\)。以 \(\mathbf r\) 记三位移，\(R^2=t^2+|\mathbf r|^2\)。有
\[
    P^{-2}\big[Z^{\mathbf r}(t;X,Y,Z)-h_m\big]
           \ \longrightarrow\ \frac{t^2}{R^2}C_G(R).              \tag{PE78}
\]
此处上标直接指实际位移。这个版本允许 \(P\) 远大于 H1 中的乘积。

证明按 [第 109 轮 D3–14](../../2026-12-14/physical-double109/README.md) 的双坐标解析引理，核对其输入，特别是变化中的旁观缝。以带位移的最长轴为 \(X\)，暂将该边乘 \(a>0\)，按 \((aP)^2\) 归一。原轴零位移用 PE58 的 \(s=0\) 端及 \(C_G(t)\lesssim t^{-6}\)。非零标记总热权除 \((aP)^2\) 后的上极限亦为 \(O(t^{-6})\)，因为 PE12 在每个固定 \(t>0\) 只取五个固定倍数。常数不依赖固定 \(a\)。改变实位移时，PE75 在各轴给一致连续性，先保留实际动量有界部分，尾部用非零热权支付。固定平移周数时改变 \(a\)，普通部分用割线，非零标记用半圆比较。具体在 \(|a'/a-1|=\delta\to0\) 时有 \(|v_i(a'X)-v_i(aX)|\lesssim\delta(2+v_i(aX))\)，故用稍短时间付 \(O(\delta)\) 的归一代价。时长变化同理。这就给出 D3 的局部一致提取。

斜轴的 D4 按 PE74 证明中的整数比节点取上下端，使用上面的 \(O(t^{-6})\) 极限界。斜首指数为 \(o(1)\)。D5 的减法估计在两种方向直接可用。具体在时间一附近，用正二阶差和割线得到低段计数减 \(h_m\)、有符号一次和及平方和的 \(O((aP)^2)\) 界。复时间处的二阶余项允许因子 \(e^{o(1)\Re t}\)，每个复紧段上消失。高端只在实部处求和。斜低段有缝与无缝之差用 D5 的真实换基节点估计，先选位移的反射使节点时间趋于 \((1+|v|)/2\)，倍率平方趋于 \((1+|v|)^{-2}\)，故仍有与每个固定 \(v\) 无关的极限上端。原、斜两个方向都得到 D5 的 \(C(1+|t|^2+(\Re t)^{-6})\)。有限差 D6 来自原层正权，按任一有限组位移保留即可。

如一根较小带位移的边长为 \(Y\)，用分母 \(d_Y=\lceil fY\rceil\) 的周数近似其位移，实际误差至多 \(1/f\)。\(f\to\infty\) 可选得所有较小带位移边的这些分母之积为 \(o(X)\)，正是此处的幂次假设。D7 换基时 \(q\) 要为全部这些分母的公倍数，故
\(q=Xa/(u-v)+o(X)\)
总能做到。此修改保持同一实位移极限，固定斜角下的时间改动仍为 \(o(1)\)。同一批近似用于有、无待检轴位移和旁观缝的有限差，故保留 D6。这样 D7、D8 的原斜两种读数关系已建立。

余下 D9–14 只涉及上述极限函数。以面积和短周期半径作对数卷积，两个复角域拼合，D5 将 \(\pm i\) 处的极点阶数限制为二。偶性及倒数变换只留常数项与 \(z^2/(1+z^2)^2\) 项。D6 在原、斜轴的虚半径上给后一项的相反符号，有旁观缝时用无旁观缝的界，故此项消失。去卷积后，把 \(X\) 上的实际位移 \(r\) 消去，时间变为 \(R_1=(t^2+r^2)^{1/2}\)，该轴长度变为 \(aXt/R_1\)，原归一读数多乘 \(t^2/R_1^2\)。其他实际位移不变。新倍率仍固定，余下带缝轴按长度递减重复，最后读 PE58 的 \(s=0\) 端。乘子相消为 \(t^2/R^2\)，即 PE78。

### 10.14　同一三维动量谱上的全部坐标对

固定 §10.11 的取等假设及 \(s>0\)，令 \(N=\lambda^{-1/7}\)。取三长空间
\[
             sN^4,\quad N^2,\quad N,\qquad P=s/\lambda .
\]
在这一盒中以 \(t\) 为时间，按原动量 \(p_j=2\pi n_j/X_j\) 及能量 \(v_i\) 取谱测度，每份乘 \(h_m^{-1}=\lambda^2\)。在任意固定正时间的热权下，存在共同提取及一份极限测度
\[
 \begin{split}
  \Lambda_s&\ge0,\qquad
     (E,\mathbf p)\in[0,\infty)\times\mathbb R^3,\\
  \int e^{-tE}(1+|\mathbf p|^{2j})d\Lambda_s&<\infty
                    \quad(t>0,\ j\in\mathbb N),\\
  \mathcal B(s,t,\mathbf r)&=\int e^{-tE+i\mathbf r\cdot\mathbf p}
                                                    d\Lambda_s .
 \end{split}                                                      \tag{PE79}
\]
其每个坐标对的变换都满足 PE70–73。对该对内较长的一根作 \(r_1\)，较短的一根作 \(r_2\)。PE70 的概率律在此只保证在各自**固定的 \(s\)** 所用的长宽比上存在，改变 \(s\) 可改变其中一根边长。PE73 用到的真实动量二阶矩来自同一份 \(\Lambda_s\)。

确实总热权由 PE58 控制，能量由稍短时间紧截，动量由 PE75 紧截。先在稠密时间集共同提取，再用较短时间上端延伸。PE77 对任意固定有界动量窗可去掉截断，最后送窗上端到无穷给全部极限矩。此处已有真实三维动量的弱收敛，不再依靠只测有理角后的连续延拓。

选任意两根做位移轴，长度 \(x>y\)，令 \(V=xy\)。剩余长边当时间。为读取该倾斜空间的二阶和，将这根时间暂取 \(D=N^{1/2}\)，并取 \(d=N^{1/4}\)。有 \(\lambda DV\to0\)，PE78 给这一对实际位移的完整二次系数。在 \(d\) 及各固定倍数处，PE58 的小参数端和 PE12 给倾斜迹减 \(h_m\) 的 \(O((dV)^2)\) 上端，因而 §10.9 的 PE59–61 证明照用。核对 PE60 时，用固定二次幂 \(j\) 把单位放大，三长变为 \(d/j^2,x/j,y/j\)，新单位的 \(a_{1,1}(t)\) 等于 \(j^3 a_{j,j}(jt)\)，由 PE66 至多 \(O_{j,t}(\lambda)\)。故对每个固定 \(j\) 都能在新单位使用小参数端。PE60 所需的常数仍与 \(j\) 无关，因新单位下使用的是同一基本上端 \(P'\lambda'\le1\) 及 PE6，或用原层 PE58 于短边 \(jt\) 后用 \(C_G(jt)\lesssim(jt)^{-6}\)。这里的 \(x,y\) 已可超出 H1。

因此在倾斜空间的时间 \(s'/(\lambda V)\) 上，对任意 \(s'>0\) 的 PE67–68 证明及 PE69 的 \(M=t\) 部分均成立，保持选中的两个空间长度不动。实位移可先用有理周数逼近，在 \(d,D,s'/(\lambda V)\) 各处由 PE75 及较短时间去尾。每次按序比较只在对齐后的同一角上使用。欲用 PE69 的另一读法，若 \(r_1>0\)，取整数 \(q\) 最近于 \(x/r_1\)，\(r_{1,m}=x/q\)，\(r_{2,m}=y\,\mathrm{round}(q r_2/y)/q\)。因 \(y/x\to0\)，两位移都只改动 \(o(1)\)，整除条件精确成立。新形状 \(x'=qt,y\) 的两根幂次未改，\(r_{1,m}\to r_1\)，上面的证明同样适用。于是 PE69 成立。\(r_1<0\) 用反射。最后取 \(s'=s\)，各对都读回同一只三维盒。每一对的推理允许另取子列，因为 PE79 已经先行固定，三个坐标对有限，可依次保留。由 PE71–73 可在同一 \(\Lambda_s\) 检验全部轴的二阶矩。

### 10.15　取等必有一个定量的四阶位移偏差

现在可以把 §8 的条件检验改写成原极限上**不再附加 PE36** 的必要条件。设
\(\mathcal B_{\rm rad}\) 为 PE36 中取 \(\pi=(4\delta_1+\delta_{-4})/5\) 的候选函数。记
\[
   \nu_{2j}=\int_{\mathbf p}|\mathbf p|^{2j}d\Lambda_s,\qquad
   \nu^{\,\rm rad}_{2j}
    ={\cal L}^{-1}_{t\to E}\big[
          (-\Delta_{\mathbf r})^j\mathcal B_{\rm rad}(s,t,0)\big],
       \quad j=0,1,2 .
\]
右式指先求导再置 \(\mathbf r=0\)，按 PE38 的级数取有符号逆热变换。由 PE71 在零位移取等，\(\nu_0=\nu_0^{\,\rm rad}\)。置 \(l=19/22,\ X=skE^3\)，在正能量窗 \(430\le X\le540\) 内有如下测度序，
\[
 \boxed{\quad
     (\nu_4-\nu_4^{\,\rm rad})-2l E^2(\nu_2-\nu_2^{\,\rm rad})
             \ \ge\ \frac{E^3 X^2}{5000}\,dE .
 \quad}                                                          \tag{PE80}
\]
确实实际 \(l^2 E^4\nu_0-2lE^2\nu_2+\nu_4\) 是非负测度。候选的对应密度由 PE38 给出，乘 \(10^6/(E^3X^2)\) 后在该窗至多为 \(-200\)。[check.py](check.py) 将 \(n\le14\) 之和当作 \(X\) 的十二次多项式，在整个区间直接核对 Bernstein 系数，余项以 \(X=540\) 的绝对级数支付。两式相减即得 PE80。这个偏差涉及同一份三维测度上的 \(p_i^2 p_j^2\) 和 \(p_i^4\)，故各坐标对确实足够。

至此，实际三维位移谱及其四阶矩的存在已在上述取等假设下得到。仍缺的是把 PE80 左端证明为零或压到其右端以下。PE78 只辨认小参数的二次系数。PE70 在位移处给出支撑和二阶矩，尚未确定全部倾斜谱的指数读数。

### 10.16　换成斜时间后逐根配对，二阶位移必须取径向值

实际上 PE79 在三个坐标轴上都能把 PE73 收紧到等式。继续只取 §10.11 的取等假设。对任一轴 \(i\) 有
\[
 \boxed{\quad
 \int p_i^2 e^{-tE}d\Lambda_s(E,\mathbf p)
          =\frac{16X}{5t^2}(e^X-e^{-4X}),\qquad X=sk/t^3.
 \quad}                                                          \tag{PE81}
\]
这是 PE36 在 P40 两点律的二阶导数。关键是对位移很小的倾斜谱和无位移谱建立一份不混合两个端点的耦合。

**斜空间读成正谱。** 沿一根待检空间圈 \(x\) 位移 \(r\)，不妨先取正有理 \(t,r\)，\(r<t/4\)。取任一另一长边 \(y\) 作为旁观，剩下的长边记为 \(T\)。仍以 \(T\) 切开。考虑 \((t_{\rm old}+x_{\rm old},x_{\rm old}-t_{\rm old})\) 坐标中的两个周期
\[
                   (u,v),\quad(0,W),\qquad v/W\in\mathbb Q .
\]
保持 \(v,W,y\) 不动，使 \(u\) 在 \(t\) 附近的固定正紧段变化。沿 \(T\) 切开时这两列只在空间商格中，故有真实正整数谱，记 \(e^{-T e_j(u)}\)。核对此处的极限时，可以先取 \(u/W\) 为有理数，照 [第 107 轮 (17)–(19)](../../2026-12-14/physical-mark107/README.md) 沿 \(T\) 切开。在每个固定斜角的实 \(u\) 上，斜时间读法由 [SECOND](../../2026-12-13/physical-shift87/SECOND.md) 连续恢复，较短 \(T\) 处的无缝上端给沿有理 \(u\) 逼近的正谱尾界，因此保留整数重数。

沿 \(u\) 复化，任意固定 \(T\) 的扭迹模至多是实部处的无缝斜迹 \(D(\Re u,W;T,y)\)。在稍宽的实紧段内，该正迹由 \(W/u\) 为整数的相邻节点凸插值上控。每个节点至多为普通迹 \(Z(T;W,y,u_j/2)\)，因为原轴时间为 \(u_j/2\)，去平移后再以 \(T\) 作时间。PE66 以及 \(W,y\to\infty\) 给这些普通迹的首指数
\[
                     Wy\,a_{W,y}(u_j/2)\le C_t Wy\,\lambda .
\]
对任意固定的正步长及其整数倍，因此有幂和所需的统一复上端，乘法常数可依赖当层、形状、步长。用 [SECOND (9) 的半圆证明](../../2026-12-13/physical-shift87/SECOND.md)，统一上端可取 \(M=(C_t+1)Wy\lambda\)。在证明中只需严格大于首指数，或先将 \(T\) 单位除以 \(Wy\lambda\)，再用常数上端。半圆半径可取 \(c_t>0\)。从而对从小到大排序的实谱，
\[
       |e_j(u)-e_j(u_0)|
          \lesssim_t |u-u_0|[Wy\lambda+|e_j(u_0)|].              \tag{PE82}
\]
按重数在交叉点连续排序即可。这里依赖的是 \(u\) 的正时间闭合和 \(T\) 的整数副本，未把实际位移 \(r\) 当作一个复时间。

**同一 \(W,v\) 的两次整基还原。** 取 \(q\) 为最近于 \(x/(t+r)\) 的整数，令
\[
 W=2qt,\quad v=r-t,\quad u=t+r,\qquad
 q_0=\mathrm{round}\!\left({W\over2(t-r)}\right),\quad
 t_0=W/(2q_0),\quad r_0=t_0+v,\quad u_0=2t_0+v .
\]
在终点，第二列加 \(q\) 倍第一列得到 \((qu,qu)\)，是原轴纯空间周期 \(x_1=qu\)。起点同理得 \(x_0=q_0u_0\)。所以两次分别是 \(t,r,x_1\) 与 \(t_0,r_0,x_0\) 的普通轴倾斜谱。这里
\[
  x_1/x\to1,\quad x_0/W\to1/2,\quad r_0\to0,\quad
  t_0\to t-r,\quad |u-u_0|\le2r+o(1).
\]
真实格只用整数换基。终点从 \(x_1\) 改回 \(x\) 在归一热迹上只差 \(o(1)\)，用 PE75 及 PE78 前的保标记连续性。起点位移趋零，用同一连续性。两个空间各自在固定的 \(s'/(\lambda x_j y)\) 时长读取指数律，任意固定 \(s'>0\) 均适用，故其概率边缘由各自的全部热变换唯一确定。

给两端的实际 \(e_j\) 依次乘 \(-t_0^3/(k\lambda x_0 y)\)、\(-t^3/(k\lambda x_1 y)\)。起点概率极限为 \(A\sim(4\delta_1+\delta_{-4})/5\)，终点为 PE70 的 \(Y\)，此处 \(M=t\)。由 PE82，起点在任一固定归一有界窗中的根，在终点仍在固定有界窗中。共同编号乘 \(h_m^{-1}\) 取极限，得到
\[
             |Y-A|\le C_t r\qquad\text{几乎处处}.                \tag{PE83}
\]
具体可先在起点取含 \([-4,1]\) 为内区间的固定窗，其归一计数趋一。终点这批根的极限被终点所有有界窗的概率律支配，因质量也是一，故正是该概率律。比例 \(t^3 x_0/(t_0^3 x_1)=1+O_t(r)+o(1)\)，未将两只盒的体积因子当成相同。

**用真实方差亏量消去误差。** 记 \(\delta=A-Y\)，则 \(\mathbb E\delta=0\)。在 \(A=1\) 的组中 \(\delta\ge0\)，在 \(A=-4\) 的组中 \(\delta\le0\)。所以 \(2\mathbb E A\delta=5\mathbb E|\delta|\)，且由 PE70，
\[
        4(1-H)=5\mathbb E|\delta|-\mathbb E\delta^2,\qquad
        \mathbb E\delta^2\le C_t r\,\mathbb E|\delta|.
\]
因 \(1-H=4r^2/t^2+O_t(r^4)\)，有 \(\mathbb E\delta^2=O_t(r^3)\)。对固定 \(X>0\)，
\[
  \mathbb E(e^{XA}-e^{XY})
      =\frac X2(e^X-e^{-4X})\mathbb E|\delta|+O_{X,t}(r^3)
      =\frac{2X}5(e^X-e^{-4X})(1-H)+O_{X,t}(r^3).
\]
两边乘 \(2/r^2\) 送 \(r\downarrow0\)，由 PE79 的二阶矩得 PE81。先沿有理 \(r\) 取导数，再用热矩连续性延到实 \(t\)。因此 \(\nu_2=\nu_2^{\,\rm rad}\)，PE80 的必要偏差现在**全部落在四阶矩上**。

### 10.17　取等强迫热秩阶的锥外副本

将 PE81 三轴相加，按 PE38 的办法反演。在 \(E>0\) 置 \(X=skE^3\)。有
\[
 \begin{pmatrix} E^2 d\nu_0\\ d\nu_2\end{pmatrix}
  = E X^2 \sum_{n\ge2}
      \frac{(4+(-4)^n)X^{n-2}}{5\,n!(3n-1)!}
                \begin{pmatrix}1\\4/(3n+1)\end{pmatrix}dE .
\]
在整个 \(507\le X\le535\) 内，
\[
 \boxed{\quad d\nu_2-\frac{101}{100}E^2d\nu_0
                         \ \ge\ 10^{-6}E X^2\,dE .\quad}          \tag{PE84}
\]
[check.py](check.py) 对 \(n\le14\) 的差乘 \(10^6\)，其十二次多项式在此区间的 Bernstein 系数都大于 \(1.8\)，尾项用 PE80 的相同上端。故对每个固定 \(s>0\)，必有
\[
 \boxed{\quad
   \liminf_m\frac1{h_m}\#
    \big\{i:\ 507<skv_i^3<535,\quad
             \sum_{j=1}^3(2\pi n_{ij}/X_j)^2>1.01\,v_i^2\big\}>0 .
 \quad}                                                          \tag{PE85}
\]
这里 \((X_1,X_2,X_3)=(sN^4,N^2,N)\)，均为同一物理层内的长度。若有下极限为零的子列，在其上取 PE79。PE84 使该开集的极限质量严格正，与开集下极限不等式矛盾。也可先选一个紧能量内窗再以正时间热权作弱收敛。用 \(w_i=v_i+a_m(X_1,X_2,X_3)\) 替换亦同，因为附加的首指数为 \(o(1)\)，对开集中的任意紧子窗先保留严格余量。

[第 110 轮 K42](../physical-cone110/EUCLIDEAN.md) 给固定形状剩余聚点的每根欧氏锥。PE85 所在的物理空间随层增长至 \(P\asymp\sqrt{h_m}\)，不能把 K42 直接用于它。排除 PE85 只需在这段固定能窗上证明锥外副本为 \(o(h_m)\)，可以容许稀疏例外。这将排除上述三次幂取等情形，仍须处理未取等的压力曲线。

### 10.18　用两向无限压强代替固定小盒的条件

对普通谱的 PE79–85 还有一条入口。保留 H1 的原运行和同一 \(G\)，令 \(H=h_m^{1/6},\ \lambda=H^{-3}\)。可将 PE66 及三次幂取等条件整体换成对每个固定 \(t>0\) 有
\[
 \boxed{\quad
      H\,{\cal P}_m(\infty,\infty,t,t)\to0,\qquad
      \limsup H^3 t p_m(t)\le k t^{-3},\qquad
      C_G(t)=2k^2t^{-6},\quad k>0 .
 \quad}                                                          \tag{PE86}
\]
此时存在一列充分慢增的二次幂 \(B=B_m\to\infty,\ B=H^{o(1)}\)，使 PE79–85 对每个固定 \(s>0\) 在以下空间成立，
\[
                      sH B^2,\quad H,\quad H/B^2 .                \tag{PE87}
\]
这条入口允许 \(\sqrt{h_m}\,a_{1,1}(t)\) 没有已知上端。按以下顺序选取慢列，不使用倾斜版或磁版的第 115 轮结论。

**较小立方的起点。** 记 \(A_m\) 为不超过 \(H\) 的最大二次幂，\(\alpha_m=H^3/A_m^3\)，可沿子列取 \(\alpha_m\to\alpha_*\)。[第 115 轮 P8、P12、P19–22](../physical-pressure115/README.md) 的输入由 PE86 给出。对小于一的固定短边，先以任一固定更早层 \(m-j\) 作单位。此时两向无限条件用 \(t=2^{-j}\)，\(h_{m-j}=h_m+O_j(1)\)，故 P8 仍成立，原短边可放进大于一的范围。层移后 \(A_m\) 与相应二次幂只差固定档数，必要时再取子列。换回原单位时，\(P=Txy\) 乘固定的长度倍率立方，\(C_G\) 乘相反的六次倍率，由固定形状的共同减法及 \(h_{m-j}-h_m=O_j(1)\) 得到。

取固定整数 \(a_1,a_2,a_3\)，三长为 \(A_m 2^{a_i}\)。P12 的有限次换轴把它们改成 \(A_m 2^{\sum a_i},A_m,A_m\)，误差为 \(o(h_m)\)，因为固定倍率下 P12 的指数为 \(O(1)\) 且多项式为 \(O(H^{9/4})\)。所以相应的 \((Z-h_m)/P^2\) 极限是
\([F(\sigma,t)-1]/\sigma^2,\ \sigma=2^{\sum a_i}/\alpha_*\)，这里 \(F\) 是 P22 的概率热变换。其二阶矩给该比值在 \(\sigma\downarrow0\) 时趋于 \(C_G(t)\)。先固定所有整数档，再向负档移动。短边的内紧段一致性可用沿 \(t\) 的凸性和稠密集取值。

据此可按对角线选 \(B=2^{j_m}\) 充分慢，使
\[
       L=A_m/B^{10},\qquad \ell=A_m/B^9
\]
满足以下两项。其一，三边在 \(L,2L,4L\) 的全部组合以及 \(\ell\) 的立方上，\((Z-h_m)/P^2=C_G(t)+o(1)\) 于所有固定短边紧段。其二，\(a_{L,L}(t)/\lambda=O_t(1)\)，且
\((a_{L,L}(t)-t p_m(t))/\lambda\to0\)。
后一项用 P3 连用两次即可，因为
\[
 0\le a_{L,L}(t)-t p_m(t)
   \le t\left[2L^{-2}{\cal P}_m(\infty,\infty,1,t)
                    +L^{-4}{\cal P}_m(\infty,1,1,t)\right].
\]
除 \(\lambda\) 后第一项至多为
\(C_t B^{20} H{\cal P}_m(\infty,\infty,\min(1,t),\min(1,t))\)，可按 PE86 选慢。第二项至多为 \(O_t(B^{40}/H)\)，由固定形状首指数有界得到。此处先在正有理左端对角选慢，单调性给所有内紧段。

**从这批起点恢复普通形状比较。** 对三长均比 \(L\) 大无穷倍、\(P\lambda=O(1)\) 的普通谱，复用 §§10.4–10.8。核对三处变动。

* PE6 的起点改为 \(L,2L,4L\) 上的混合取值，共 \(3^3\) 种。凸割线及二阶差足够。直接用 \(L,2L,4L\) 的非对称割线差。它逐根支付 \(\sum(2Lv_i)^2e^{-2Lv_i}\)，由 \(2e^u+e^{-2u}-3\gtrsim u^2\) 即见。轴向伸长时只需在 \(2L\) 及以上取目标值。
* 对 PE60 固定二次幂 \(j\)，在原层短边 \(jt\) 上工作。起点的归一上端可取 \(2C_G(jt)\)，所需起始层可依赖 \(j\)。各次伸长时 \(P\lambda\to0\)，三个指数因子都趋一。故最终二次上端在层上极限中仍至多为 \(C C_G(jt)\lesssim_t j^{-6}\)，前一常数与 \(j\) 无关。对倾斜空间先按 PE12 删缝，所用短边 \(jt,\ldots,5jt\) 都有同样的 \(j^{-6}\) 费用。这里无需知道放大 \(j\) 倍后落在 H1 内。
* PE61 的终点可用 \(\ell\) 的立方。若某一目标长边小于 \(\ell\)，就先缩到共同 \(d_*\le\ell\)，再从 \(\ell\) 的立方同样缩到 \(d_*\)，两条路径的 \(P\lambda\) 均趋零。PE64 只用普通投影时可直接取普通全迹，不需要 PE53。这样取得普通 PE58 的两式。

**三维谱。** 对 PE87 每个待检坐标对取 \(D=H/B^5,\ d=H/B^7\)，故 \(D\gg d\gg L\) 且 \(\lambda Dxy\to0\)。PE74–77 只需 \(P\le X_i^{b}\) 的固定粗幂，各轴现在都可取 \(b=4\)。PE78 对两个位移只用了较长轴与较短轴的比趋于无穷及上述粗幂，分母取 \(\lceil fY\rceil=o(X)\) 仍可行。因此 PE79 得到同一盒的三维正测度。PE69 的实际首指数上端来自上面已证的 \(a_{L,L}(t)\) 比较。PE82 的 \(W,y\) 也比 \(L\) 大无穷倍，所以半圆上端仍成立。其后的证书与计数不变。

如在选择 \(B\) 前没有固定 \(\alpha_*\) 和 P22 的共同读数，可先对任一给定子列提取它们，结论在该提取上成立。为避免另加一致可积性，若只调用 P22 的逐子列形式，本节的存在结论一律按先提取再选慢列读取。

### 10.19　可直接在标准立方盒上检验 PE85

PE79 的三维正测度、PE80–85 不需要两个位移分量同时取非零。故在 §10.11 的条件或 PE86 下，这些结论还适用于任意
\[
         X_j/H\to c_j>0,\qquad H=h_m^{1/6},\qquad
                   s=c_1c_2c_3 .                                \tag{PE88}
\]
特别可直接取 \(X_1=X_2=X_3=H,\ s=1\)。在 PE86 的入口，若关注 PE85 的下极限，可以在任一假定失败的子列上再作 §10.18 的提取并选慢列。最终的 PE88 不依赖这条慢列，故 PE85 的下极限结论对原列成立。

为核对范围，PE74–77、PE79 的紧性及高阶热矩只用固定粗幂，三根等长也成立。给第 \(i\) 根实际位移 \(r\) 时，固定它与任一另外的长边，第三根仍作大时间。按 §10.14 或 §10.18 先用 \(D,d\) 读取二阶和。PE78 只需单轴位移，D7 不带旁观位移，不要求长边比值分离。PE69 只用 \(M=t\) 的部分，因为 PE81 只看 \(r\to0\)。在 PE82 前后用到的固定倍数改动仍在相同的范围。因此逐轴取得 PE81，三个二阶数同属 PE79 的一份正测度。PE80 用的是这份测度的非负平方与候选解析密度，不需要给实际混合四阶值另套径向公式。PE84–85 随即成立。这里没有将 PE70 对两个同时非零位移的区间推广到等长盒。

**还可怎样核对压力条件。** 若只用 [P8](../physical-pressure115/README.md) 的原上端，在所有固定 \(t>0\) 假定
\(H{\cal P}_m(\infty,\infty,t,t)=O_t((\log h_m)^{1/3})\)，
另对每个固定 \(a,t>0\) 直接知道
\(H^3[a_{aH,aH}(t)-t p_m(t)]\to0\)，
则可用这两项替代 PE86 的第一项。确实固定倍率下 P12 所需的指数至多 \(O((\log h_m)^{1/3})=o(\log h_m)\)，仍有 \(o(h_m)\) 的误差。参考方盒压力误差可按固定 \(a\) 再选慢列。若只在稠密短边上已知该收敛，可在所有所需有限节点取稠密集。对一般实 \(t\)，在实紧段内，\(a_{aH,aH}(t)\) 和 \(t p_m(t)\) 都是非负凸函数，前者由把普通时间送至无穷取首指数得到，后者再令两个轴伸至无穷得到。稠密点处的归一上端遂给缩小紧段上的一致收敛误差。其余步骤与 §10.18 相同。这个替换没有从 P8 本身推出参考方盒压力误差。

### 10.20　不逐根分辨的有限热迹检验

在 PE88 取 \(E_*=(521/(sk))^{1/3}\)，\(\beta=(\log 2)/E_*\)。对整数 \(n\ge1,\ 0<\delta<\beta/2\)，写 \(t_j=(n+j)\beta\)。以 \(Z(t)\) 记同一只盒的普通迹，\(Z_i^\delta(t)\) 为沿第 \(i\) 根空间圈实际平移 \(\delta\) 的迹，取实部。定义
\[
\begin{split}
  D_\delta(t)
   &= \frac{2}{\delta^2}\sum_{i=1}^3[Z(t)-\Re Z_i^\delta(t)]\\
   &\hspace{5mm}
       -\frac{101}{100\delta^2}
                    [Z(t-\delta)-2Z(t)+Z(t+\delta)] .
\end{split}
\]
则对充分大的某个**固定** \(n\) 和充分小的固定 \(\delta>0\)，
\[
 \boxed{\qquad
    \liminf_m h_m^{-1}
          \sum_{j=0}^n(-1)^j\binom nj D_\delta(t_j)>0 .
 \qquad}                                                         \tag{PE89}
\]
不需要把积分中的实位移导数与原层未截断动量矩交换。真实平移若要用有理周数实现，可沿每层取足够精的近似，先在该层控制有限项误差。

确实任一副本在这份和中的因子为
\[
 [e^{-\beta v}(1-e^{-\beta v})]^n
       \frac{2}{\delta^2}
       \left\{\sum_i(1-\cos(\delta p_i))
                        -1.01[\cosh(\delta v)-1]\right\}.
\]
取偶数 \(n\)，则在 \(|\mathbf p|^2\le1.01 v^2\) 的每一份上都非正，负能量亦包括。先固定 \(n,\delta\) 按 PE79 过限，再送 \(\delta\downarrow0\)。支配收敛由极限热矩给出，得到
\(\int [e^{-\beta E}(1-e^{-\beta E})]^n (d\nu_2-1.01 E^2d\nu_0)\)。
括号在 \(E_*\) 唯一取最大值 \(1/4\)。取其中一个小闭邻域完全落在 PE84 窗内，补集上有严格较小的最大值。再取更小内窗使其最小值严格超过该补集最大值。内窗由 PE84 给正质量，外部总变差乘一次括号即有限，因而充分大的偶数 \(n\) 使积分严格正。

最后核对固定 \(\delta\) 的选择。如沿 \(\delta_j\downarrow0\) 可以选到 PE79 的极限测度使读数无法保持严格正下端，由 PE77 在稍短时间给出的**共同**四阶热矩上端，空间差分相对二阶导的绝对误差至多 \(C_n\delta_j^2\)。时间的误差同阶，用普通短时的四阶能量矩。PE81 的二阶读数对所有提取相同，这就排除了该情形。PE89 的节点和系数都是有限的，未给出统一最小 \(n\) 或最大可用 \(\delta\)。它只是在同一取等假设下应出现的正读数，取得这一正号本身仍不排除该假设。

**可固定一组节点。** 对 PE89 另取 \(N=n=2048,\ \beta=(sk/1564)^{1/3}\)，仍有相同结论。记
\(B_N=\int_0^1 x^{N-1}(1-x)^Ndx\)，
\(H_d\) 为 \(1/N,1/(N+1),\dots,1/(2N)\) 的 \(d\) 次完全齐次对称多项式。则先过层极限、再令 \(\delta\downarrow0\) 所得导数读数乘 \(\beta^2/B_N\) 恰为
\[
  \sum_{\ell\ge2}
  \frac{(4+(-4)^\ell)1564^\ell\,3\ell\,[400-101(3\ell+1)]}
       {500\,\ell!}\,H_{3\ell+1}
                    \ \in\ (1.338,1.339).
\]
公式由 PE81 和无位移 P40 的二阶时间导数展开。取 \(u\) 小，积分 \(x^{N-1-u}(1-x)^N\) 分别用二项式和逐次分部积分求值，得到
\(\sum_j(-1)^j\binom Nj/(N+j-u)=B_N\prod_{i=N}^{2N}(1-u/i)^{-1}\)，比较幂次即得。

[check.py](check.py) 用 \(10^{-140}\) 的向外舍入，按 \(i=N,\dots,2N\) 逐个乘入 \((1-u/i)^{-1}\)，取至 \(\ell=20\)。对 \(d\ge61\)，
\(H_{d+1}/H_d\le (2+d/N)/(d+1)<1/30\)。
确实把每个 \(d+1\) 次单项式按各变量次数加权删一因子，回到某个 \(d\) 次单项式，所得因子和至多 \(\sum_i 1/i+d/N\)。其余系数的相邻绝对比至多 \(5\cdot1564\cdot 2/21\)，故整项绝对比小于 \(1/2\)，余量由第 20 项的绝对值支付。这个证书给出 2049 个基准时间的选择，未估计有限精度下直接相消的数值稳定性。

## 11　反向谱表与尚未消去的自由度

### 11.1　满足 PE1 等号的有限副本

取整数 \(M\to\infty\)，\(h=32M^2+1\)。每个普通电角色给 \(2M^2\) 份正号和同数负号
\[
          v_i=\pm\frac{xy}{4M z^3},\qquad
          a(z)=\frac1{4M z^3},\qquad Q=0 .
\]
给中性再添一个 \(v=0\)。所有平移整数为零。可用 \(4M^2\) 个八点正则轨道与一个孤立点实现，转移在每个轨道上为对应的正标量乘恒等。普通无插入迹为 \(1+32M^2\cosh(Txy/(4M z^3))\)，非零电迹为 1。每个非空静态磁图只给一个中性零指数，秩二、四均为 1。于是各正投影在所有正时间有逐点非负核的有限例，且同一盒的 G6 次序成立。

取 \(\epsilon=M^{-2}\) 的 H1 尺度，二长边窗中所有副本都可保留，\(w_i=v_i+xy\,a(z)\) 的最小值为零，八份平方和各为 \(1/(4z^6)\)（除 \(V^2\) 后）。故
\[
      C=z^{-6},\qquad A=B=D=K=0,\qquad
      Y_0=Y_\parallel=Y_\perp=C/8 .
\]
PE25 的两向界由 \(3(z-\tau)\le z((z/\tau)^3-1)\) 给出。按三维体积重算，平方和为 \(2z^{-8}\)，与 PE8 对接。PE31 的普通总极限为
\[
           2\tau^{-6}\big[\cosh(s\tau^3/z^3)-1\big].
\]
PE35 成立，因为第 \(2j\) 次项的正密度只乘 \(\sum_d\mu_{\rm ar}(d)d^{-8j}>0\)，后者也可由 \(\sum_{d\ge2}d^{-8j}<1\) 看出。取 \(C=t^{-6}\) 的高端普通能量测度为 \(E^5dE/120\)，八分均分，磁高端全零。PE23 用 \(K=0\) 直接通过。即使单独要求 PE36，\(\pi=(\delta_1+\delta_{-1})/2\) 也有联合正性。确实
\[
 \frac{t}{(t^2+|\mathbf r|^2)^2}
      =\frac1{8\pi}\int_{\mathbb R^3}
                         e^{-t|\mathbf p|+i\mathbf r\cdot\mathbf p}d^3p,
\]
径向积分可直接核对。偶次幂对应这些正测度的卷积。

这个有限例只实现两长边的低窗与给定时间方向的热核。高端另按极限能量测度及模数分布核对。若试图把低窗的有限迹直接当四维矩形全谱，将 \(z\) 与一根长时间交换会改变 \(\cosh\) 内的幂次，故失败。它也没有正核严格改善性、所有形状的共同四维谱或同一 Wilson 历史。其用途是说明即使加入各扇区两侧重数、真实减法、指定高次正性和四阶测试，仍需新的约束来封闭反证。

### 11.2　非零公共余量不是模数算术自动排除的

再取 \((C,A,B,D)=(80,40,16,8)t^{-6}\)。PE16 给 \((M_0,M_1,N_+,N_-,K)=(24,8,15,7,3)t^{-6}\)。此时 \((Y_0,Y_\parallel,Y_\perp)=(33,17,5)t^{-6}\)。对公共密度 \(E^5/120\)，\(T_d\) 只乘 \(d^{-6}\)，所以 PE23 的 \(\mathfrak Q_F\) 系数是奇数原始因子乘 \(F-(F+3K)/256\)，四份均正。§5.3 明确给出所有模数的非负分布。

这张表还能和一份带实际**中心置换轨道**的低窗例相配。以 \(G_2=\mathbb F_2^3\) 记空间中心群，\(p=(0,0,1)\) 是短轴电角色，\(R_{\rm reg}\) 是正则八点轨道，\(Q_\alpha=G_2/\ker\alpha\) 是两点轨道，\({\bf1}\) 是固定点。各行都取 \(n\) 份。表中正、负两种符号各用一份同样的轨道串，给轨道上每一点 \(v=\pm xy/(\sqrt n\,z^3)\)。末列的轨道只用一次，给 \(v=0\)。

| 静态磁图 | 每一符号的轨道 | 零指数轨道 |
|---|---|---|
| 空 | \(5R_{\rm reg}+12Q_p+16{\bf1}\) | \(12\sum_{u\cdot p=1}G_2/\langle u\rangle\) |
| 仅 \(XY\) | \(16Q_{\mathbf m}+8{\bf1}\) | 无 |
| 有边接短圈 | \(4Q_{\mathbf m}+8{\bf1}\) | \(24Q_{\mathbf m}\) |

零指数普通列中，中性出现 48 次，\(p\) 不出现，其余六种各 24 次。合计 \(h=352n,\ H_2=80n,\ H_4=16n\)，PE5 五格为 \((114,34,48,32,0)n\)。各轨道上取 \(e^{-Tv}\) 乘恒等核，逐点非负，与中心作用对易。磁行只出现 \(0,\mathbf m\)，故所有磁整圈补偿在这些轨道上为恒等，平移可以全取平凡。三类正投影的活跃正负根数分别给 PE18 的系数。更直接地，令 \(k_\eta=z^6 K_\eta(z)\)，四类电扭迹都是
\[
         H_\rho+2n\, k_\eta
           \left[\cosh\!\left(\frac{Txy}{\sqrt n\,z^3}\right)-1\right].
\]
各固定长时间读法中的 G6 上下序与 PE10 主项逐一成立。取 \(Q=0,\ b=1/(\sqrt n\,\tau^3)\) 时，PE25 仍按前例检查。PE31 的余量乘各自 \(k_\eta\)，PE35 仍逐个偶次幂非负。这个例子没有把三长边高能读数与两长边低根拼成同一套各轴可交换的正整数谱，亦不能充当真实 Wilson 反例。

## 12　同轮物理对照

沿 [真紧圆对照](../../2026-12-14/physical-neutral106/CONTROLS.md)、[第 118 轮 C36–39](../physical-cross118/README.md) 及[固定临界短边](../physical-cold130/README.md) 的单位。为避免与 PE16 混淆，本节用 \(K_{\rm th}(j)\) 表示归零热迹，\(X=K_{\rm th}(1)^2/K_{\rm th}(2)\)，\(1+V_{\rm cost}/X=K_{\rm th}(1)K_{\rm th}(3)/K_{\rm th}(2)^2\)。

**紧 \(U(1)\) 与三色 Maxwell。** 真紧 Wilson 取 \(B_0\log(1/a_{\rm lat})\)，\(B_0>8\)，先固定物理盒再连续化。平坦角给 \(X\to\infty\)，标准盒有限磁片分量给
\[
   \limsup\frac{K_{\rm th}(2)}{\sqrt{K_{\rm th}(1)K_{\rm th}(3)}}
       \le\left(\frac{2\sqrt{v_1v_3}}{v_1+v_3}\right)^{2b_0}<1,
  \qquad v_j=\coth(\pi j/32),\quad b_0=1,3 .
\]
其中 \(b_0=3\) 为三份独立积。故普通 S1 先已失败。

三色紧 Maxwell 固定 \(g>0\)，保留全部电磁整数，基准时长 \(\rho x\)。令
\(\Theta(t)=\sum_{n\in\mathbb Z}e^{-\pi t n^2}\)，
\(Z_d(t)=\prod_{\ell\in\mathbb Z^d\setminus0}(1-e^{-2\pi t|\ell|})^{-6}\)。
在 \(x=Y\to\infty\)、\(Z\) 固定时，
\[
 K_{\rm th}(j)\sim (x/(j\rho Z))^3 Z_2(j\rho),\qquad
 1+V_{\rm cost}/X\to
          \frac{64}{27}\frac{Z_2(\rho)Z_2(3\rho)}{Z_2(2\rho)^2}>1 .
\]
\(X\) 按 \(x^3\) 增长。只用沿短边的电磁通量，动量为零，能量为
\(\pi Z(g^2|n|^2+g^{-2}|m|^2)/x^2\)，其中 \(n,m\in\mathbb Z^3\)。在 \(1/(2x)<E\le1/x\) 的六维格点有 \(\asymp x^3\) 份，每个指定奇偶类仍为此阶。不能把这种通量增长当作满足 H1 的中性平台。

在 \(Y,Z\) 同时固定、只伸长 \(x\) 时，
\[
 K_{\rm th}(j)\to Z_1(j\rho)
     \prod_{r\in(Y/Z,Z/Y)}
        [\Theta(j\rho g^2r)\Theta(j\rho g^{-2}r)]^3 .
\]
两个比值即使相同也各用一次。故 \(X\) 有界，单光子 \(xE=2\pi\) 仍存在。两种形状若固定物理时长，C38 的振子积分给 \(\log X,\log(1+V_{\rm cost}/X)\) 分别为 \(x^2,x\) 阶，通量只补对数项。四边同放则自由表不变。

**四维共形窗口。** 同比例放大时若归零热迹在三个节点趋于同一有限正谱的热迹，并有真空和正能级，则 \(X\) 有界。严格对数凸给 \(V_{\rm cost}/X\) 严格正极限，热迹严格下降也使 \(c_n\) 有正极限。这是条件检查，没有据此判定具体费米子理论的相图。

**固定 \(Z_c\) 与三维 Ising。** 固定物理临界短边 \(Z_c\) 时，\(Z_c/u_m\to0\)，已离开 H1 的短边正紧段。三维最近邻铁磁 Ising 在 \(2s\times R\times R\) 周期盒、固定 \(s\ge6,\ R\ge3\) 及 \(0<\beta<\infty\) 下，C39 的两片亲和度满足 \(\alpha_R\le e^{-c_{\beta,s}^2R^2/72}\)，从而 \(X\ge K_{\rm th}(1)\ge\alpha_R^{-2/3}\)。临界值也在内。常数不随 \(s\to\infty\) 一致，这一信号不单独识别临界性。脚本以固定耦合的有限钉场链复核端点正关联步骤。Ising 自旋翻转与磁片补偿平移的群作用分开处理。

## 13　复算和边界

从项目根运行 [check.py](check.py)，只依赖 Python 标准库。

~~~sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-pressure137/check.py
~~~

本次运行通过 138,347 项有限检查，复核 25 个本地相对链接和 92 个式号。包括 7,168 个角与扇区读数、16,384 个同时正系数、真实截口的格点恒等式、两组中心置换轨道、三次余项、斜周期配对以及两段有理多项式证书。PE80 的区间上端小于 \(-202.77\)，PE84 的差乘 \(10^6\) 后下端大于 \(1.814\)。PE89 取 2049 个基准时间时，归一导数读数在 \((1.338,1.339)\) 内。另行只读复算 [第 136 轮脚本](../physical-hodge136/check.py)，原有 143,974 项通过。物理对照和少量三角、指数样例采用浮点数，区间证书使用有理数。脚本不验证无限取限、倾斜谱存在性、复解析延拓或真实运行的物理假设。

**审计结论。** H7、H40–44 的体积分母、\(Q\) 的系数与极限方向相容。H45–H52 的换轴与 H53–H55 的模二投影可由 PE10、PE20 独立复得。H56–H64 中依赖特选比例的七份等权结论，本页从磁图改在所有长宽比推出。H65 的原用途是只验所列代数条件。额外读静态磁正谱后，其等号不能保留。整个论证以真实格正性、普通 S1 全尾和上游聚点输入为条件。PE36 是单列的额外假设。对 P40 取等且满足 §10.11 或 PE86 的列，PE81 已从实际谱恢复其中二阶位移值，PE80 迫使四阶位移偏离该式，PE85 给另一条可直接计数的必要检验。仍需在同一尺度上排除热秩阶的锥外副本，且非取等压力曲线也需要另外的论证。未验证实际四维 Wilson 运行的 S1，未排除 PE1 等号附近或全部中性分支，未证明 P1b、严格有限初值或正质量隙。
