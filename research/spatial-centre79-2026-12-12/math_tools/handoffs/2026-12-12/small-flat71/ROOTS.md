# 整轴、中心井与局部截面

取 [TRANSFER](TRANSFER.md)、[SPECTRAL](SPECTRAL.md) 的三维空间。中心 \(Z=Z(G)\) 有限，因为李代数中心为零且 \(G\) 紧连通。基本盒坐标 \(0\le x_i<L_i\)，每个 \(z\in Z^3\) 定义中心平坦连接
\[
    U^z_i(x)=z_i^{1_{\{x_i=L_i-1\}}}.
\]
用 \(g\cdot X\) 表示顶点左、右规变。定义
\[
 \begin{split}
   d_z(X)&=\min_g\max_{x,i} L_i |(g\cdot X)_i(x)-U^z_i(x)|,\qquad
   D(X)=\min_{z\in Z^3} d_z(X),\qquad
   D_1(X)=\min(1,D(X)).
 \end{split}                                                       \tag{1019}
\]
各最小值可取，\(D_1\) 在全表弦距下为 \(L\)-Lipschitz。\(D=0\) 精确为这些中心平坦轨道的并。若 \(z\ne z'\)，则 \(d_z(X)+d_{z'}(X)\ge\min_{\zeta\ne1,\ \zeta\in Z}|I-\zeta|\)，因为整圈积在规变下只差共轭。下文对平坦井取距离都是在原空间表上读。未预设所有平坦场都可规变到某个中心缝。

## 1　用轴向树比较

对任意空间连接 \(U\)，设 \(q=q(U)\) 为最大面弦，\(\Theta=\Theta(U)\) 如 (1014)。有
\[
        \Theta\le C D_1(U),\qquad
        D_1(U)\le C\big(\Theta+L^3 q\big).                         \tag{1020}
\]
第一式逐圈用望远镜及伴随表示的 Lipschitz 上端。证明第二式时，先用从任一点沿坐标路到另一点的搬运比较两根同向整圈。每段交换产生的面数至多两边长度之积，全部至多 \(C L^2\)，故
\[
  \max_{x,i}\|I-\operatorname{Ad}H_i(x)\|_{\rm HS}
                                      \le C(\Theta+L^2q).
\]
同一条轴线更换起点仅共轭。对根的三个整轴积 \(H_i=H_i(0)\)，还可直接按两种顺序过周期得
\(|H_i H_j-H_j H_i|\le C L_i L_j q\)。
若 \(\Theta+L^2 q\) 超过足够小的固定常数，(1020) 已成立。否则由 \(\ker\operatorname{Ad}=Z\) 及单位附近伴随微分的单射性，可取
\[
          H_i=e^{b_i}z_i,\qquad |b_i|\le C(\Theta+L^2q),\qquad
                              |[b_i,b_j]|\le C L_i L_j q .
\]
核的认定用 \(G\) 连通，取对数的统一小邻域用紧性。括号估计先对 \(e^{\operatorname{Ad}(e^{b_i}) b_j}\) 和 \(e^{b_j}\) 取局部对数，再用
\((e^{\operatorname{ad} b_i}-I)b_j=(I+O(|b_i|))[b_i,b_j]\)。

以从零到 \(x\) 的固定轴序路径积作顶点规变。内部边在该规下距单位至多 \(C L q\)，因为只把最后一步移过三个方向中排在其后的段。越缝边先作同一整理，再把整圈移回根，故距根的 \(H_i\) 至多 \(C L^2q\)。继续以顶点
\(p_x=\prod_{j=1}^3 e^{-x_j b_j/L_j}\)
规变，取相同固定次序。内部边的额外费用至多 \(C|b_i|/L_i\)。越缝边把 \(e^{b_i}\) 移至对应轴的因子旁，代价至多 \(C\sum_j|[b_i,b_j]|\)，剩下的非中心因子只长 \(O(|b_i|/L_i)\)。这里用两次指数积分得到小指数交换误差的括号界。于是可得同一规下的逐边上端
\[
            |(g\cdot U)_i(x)-U_i^z(x)|
                         \le C\big(\Theta/L_i+L^2q\big).           \tag{1021}
\]
这证明 (1020)，且 \(q=0,\Theta=0\) 时直接给出平坦中心分类。当 \(q=0,\Theta>0\) 时 [SPECTRAL (1014)](SPECTRAL.md) 给出严格频率损失，未额外区分三元组的环面类型。

## 2　近中心区域的最近点

在归一电核 (1002) 下置
\[
     r=\beta^{-1/3},\qquad \beta\ge C_1 L^9 .
\]
用逐边支架直径至多 \(r\) 的 (1004)。在每个闭支架内取 \(U\) 最小化 \(S\)。给定 \(C_2>C_0+2\)，若 \(S(U)>C_2 V/\beta\)，电收缩即给该整个支架压缩范数至多 \(e^{-C_2 V}\)。以下只用
\[
            S(U)\le C_2 V/\beta,\qquad
           q(U)\le C\sqrt V\,r^{3/2}\le C r .                       \tag{1022}
\]
末步取 \(C_1\) 足够大，因 \(V\le L^3\)。固定小常数 \(\eta_0,\eta_1>0\)，本节附加
\[
                   \Theta(U)<\eta_0/L^2,\qquad r<\eta_1/L^6 .
\]
其余情形由 [SPECTRAL (1018)](SPECTRAL.md) 处理。与所有中心轨道取**乘积测地距离**的最近点，把该点规变到 \(U^z\) 后除去固定的中心缝。对 \(U\) 的小对数 \(X_0\)，由 (1021) 和测地、弦长的局部可比性，
\[
    R_0=\|X_0\|_2
       \le C\sqrt V \left(\Theta(U)/\min L_i+L^2 q(U)\right),
       \qquad
       (L+\sqrt V)R_0\le C(\eta_0+\eta_1^{3/2}).                    \tag{1023}
\]
确实 \(V/\min L_i\le L^2,\ L\sqrt V/\min L_i\le L^2\)，且
\((L+\sqrt V)\sqrt V L^2\sqrt V r^{3/2}\le C L^{13/2}r^{3/2}\)。
先用候选规变给距离上端，再在足够小的测地管中取最近点。无需最近点关于 \(U\) 连续。所作规变及除缝保持 \(B_\beta\)、测地距离和 \(D_1\)。

令 \(C=C_I\) 表普通实空间格旋度，\(A_I\) 为顶点差。记
\[
     H=(\ker C)^\perp,\qquad K=\ker C
                  =\operatorname{im}A_I\oplus\mathfrak g^3_{\rm const}.
\]
等号由三个方向的普通 Fourier 符号得到。正交分解
\[
       X_0=v_0+h,\quad v_0\in H,\quad h=(h_i)\ \text{常边},\quad
       a=\max_i|h_i|,\quad
       \|v_0\|_2\le C L\sqrt V r^{3/2}\le C\sqrt V r,\quad
       D_1(U)/L\le a+C\sqrt V r.                                  \tag{1024}
\]
最近点的一阶变分使 \(X_0\perp\operatorname{im} A_I\)，因为在中心缝处规轨道切向就是普通顶点差。为得 \(v_0\) 的大小，在实环境面空间写 \({\cal F}(X)=(P_p(e^X)-I)_p\)，令 \(\Pi\) 是到 \(\operatorname{im} C\) 的正交投影。所有常边 \(h\) 都满足 \(\Pi{\cal F}(h)=0\)，因面表为常值。又 \(\|{\cal F}'(X)-C\|\le C_G\|X\|_\infty\)，在 \(H\) 上 \(C\) 的最小奇异值至少 \(c/L\)。因此
\[
   \sqrt{2S(U)}\ge\|\Pi{\cal F}(h+v_0)\|_2
            \ge (c/L-C_G R_0)\|v_0\|_2.
\]
将 (1023) 的常数取小后用 (1022) 得 (1024)，末项直接测试这个规变。以下 \(C_I\) 专指旋度，常数 \(C\) 恢复为一般上界。
