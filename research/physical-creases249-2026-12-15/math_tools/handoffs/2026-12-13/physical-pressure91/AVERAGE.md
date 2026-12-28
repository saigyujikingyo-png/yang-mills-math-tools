# 用已经达到的最大立方配分做线性平均

以下推导在一张真实相容第二层普通表上完成。固定 \(u_0>0,\ U=u_0 e^x\)，
沿用 [BALANCE](BALANCE.md) 的
\(F(x)=\log Z(U^4)\)、\(b(x)=U^4P(\infty,U,U,U)\)、\(M(x)\)。
\(Z(U^4)\) 在本页指四边均为 \(U\)，体积减法与任一矩形共用。
令
\[
 \Lambda(x)=\max_{0\le y\le x} F(y),\qquad H(x)=e^{-\Lambda(x)},\qquad
 I(X)=\int_0^X b(x)\,dx .
\]
这里的 \(H\) 仅作权函数，无热熵之义。
假设
\[
 b(x)\to0,\qquad X\to\infty\ \text{沿一列},\quad
 Y=\Lambda(X)\to\infty,\qquad I(X)/Y\to c<\infty .
 \tag{20}
\]
本页和 [DUAL](DUAL.md) 将推出 \(c>3/4+2\cdot10^{-6}\)。
没有先假设 \(F\) 单调，也不要求 \(F(X)\) 本身达到最大值。

## 1　普通形状平均

取正四元组 \(\ell\)，简写 \(Z_x(\ell)=Z(U\ell)\)，全一向量为 \(\mathbf1\)。令
\[
 {\cal G}_X(\ell)=Y^{-1}\int_0^X
       H(x)\,[Z_x(\ell)-Z_x(\mathbf1)]\,dx .
\]
固定任一形状紧集，选 \(h\) 足够大覆盖全部对数坐标与下文所需的固定倍率。
记
\[
 {\cal L}_h(x)=b(x-h)+\int_{x-h}^{x+h}(b+M).
\]
允许 \(x-h<0\)，物理长度仍严格为正。
由 \(F'=4(b-M)\)、\(F\ge0\)、(20)，
\(\int_0^X {\cal L}_h=O_h(Y)\)。
在任一轴上增加长度，普通对数配分的增量至多等于该轴首指数乘新增长度。
将各边从最小立方增到目标，再增到最大立方，用压强单调性上控每个首指数，如 [第 90 轮 (P6) 之前](../physical-uniform90/AVERAGE.md)。得到
\[
 \begin{split}
 \log Z_x(\ell)&\le F(x-h)+C_h b(x-h),\\
 |\log Z_x(\ell)-F(x)|&\le C_h {\cal L}_h(x),\\
 H Z_x(\ell)&=O_h(1),\qquad
 H|Z_x(\ell)-Z_x(\mathbf1)|\le C_h\min(1,{\cal L}_h(x)).
 \end{split}                                                       \tag{21}
\]
左端固定初段改常数即可。第一行与 \(F(x-h)\le\Lambda(x)\) 是线性平均可用的原因，不需指数化最后一个误差。

写 \(\ell=(t,\mathbf L)\)，\(V=\prod L_i\)，
\[
 a_{\mathbf L}(x)=U^4 V P(\infty,U\mathbf L),\qquad
 w_j^{\mathbf L}(x)=U E_j(U\mathbf L),\quad
 Z_x(t,\mathbf L)=e^{t a_{\mathbf L}}\sum_j e^{-t w_j^{\mathbf L}} .
\]
有 \(0\le a_{\mathbf L}\le C_h b(x-h)\)。因
\(w^k e^{-t w}\le C_{k,h}(e^{-t w/2}-e^{-t w})\) 对 \(k\ge1\) 成立，
由 (21) 及首指数上端可知
\[
        H\sum_j (w_j^{\mathbf L})^k e^{-t w_j^{\mathbf L}}
                \le C_{k,h}\min(1,{\cal L}_h(x)) .                 \tag{22}
\]
因此 \({\cal G}_X\) 与各坐标的任意阶纯导数在紧集一致有界。取子列在正紧形状上局部一致收敛，记极限 \(G\)。
纯一阶、二阶导数的收敛可以直接用一致差分和高一阶导数界证明。
\(G\) 对称且 \(G(\mathbf1)=0\)。

## 2　平移平均的精确系数

对固定 \(s\in\mathbb R\)，有
\[
                     G(e^s\ell)=G(\ell)+s .                       \tag{23}
\]
以下证明亦适用于有序计数。记 \(A(x)=Z_x(\ell)\)，先把
\(Y^{-1}\int H(x)(A(x+s)-A(x))\,dx\) 的第一项换元。
端段仅 \(O_s(1/Y)\)。事实上 \(\Lambda\) 局部绝对连续，
\(0\le\Lambda'\le4b\) 几乎处处，且只在 \(F=\Lambda\) 时可能增长。这由最大值定义及 \(F'\le4b\) 得到。
因而 \(d_s(x)=\Lambda(x)-\Lambda(x-s)\) 在尾段一致趋零，
\(\int |d_s|=O_s(Y)\)。
换元后的主体为 \(Y^{-1}\int (e^{d_s}-1) H A\)。
将 \(e^{d_s}-1\) 换为 \(d_s\)，误差为 \(o(1)\)。
有 \(d_s\ne0\) 时 \(x-s\) 和 \(x\) 间有某点 \(F=\Lambda\)，故
\[
       |H A-1|\le C_{s,h}({\cal L}_h+|d_s|).
\]
必要时增大 \(h\)。
利用 \(\int{\cal L}_h=O_h(Y)\)，得换元主体等于
\(Y^{-1}\int d_s+o(1)=s+o(1)\)，证毕。
此步是保留正谱的关键，若改用 \(e^{-F(x)}\)，在 \(F\) 急降处没有同样的上端。

## 3　每个空间形状都有一份固定的低温谱密度

对固定空间 \(\mathbf L\) 定义计数
\[
 N_{\mathbf L}(x,r)=\#\{j:w_j^{\mathbf L}(x)\le r\},\qquad
 C_{\mathbf L,X}(r)=
  Y^{-1}\int_0^X H(x)[N_{\mathbf L}(x,r)-Z_x(\mathbf1)]\,dx .
\]
在 \(r>0\) 的紧集上，
\(|\mathbf1_{\{w\le r\}}-e^{-w}|\le C(e^{-w/2}-e^{-w})\)，
故 \(H N\) 一致有界、\(H|N-Z_x(\mathbf1)|\le C\min(1,{\cal L}_h)\)。
\(C_{\mathbf L,X}\) 非减且局部一致有界。对下文用的至多可数个 \(\mathbf L\) 及其全部正有理倍同步取子列，在连续点收敛到非减右连续函数 \(C_{\mathbf L}\)。
可先在有理 \(r\) 逐次选列，再取右连续版本。
在 (23) 的证明中以 \(N_{\mathbf L}(x,r)\) 作 \(A\) 完全相同。
因 \(N_{q\mathbf L}(x,r)=N_{\mathbf L}(x+\log q,qr)\)，得到
\[
 C_{q\mathbf L}(r)=C_{\mathbf L}(qr)+\log q\qquad(q>0\text{ 有理}).\tag{24}
\]

下一步用 [横轴 (R2)](../../2026-12-12/physical-thermal85/ROOTS.md)。
在固定两空间形状之间只把各轴放大或缩小，将各步大比小之积记为 \(B\)。
以 \(U\tau\) 为比较的左端，\(\tau\) 固定足够小，首指数误差乘 \(U\) 后
至多 \(C_\tau b(x+\log\tau)=o(1)\)。
其乘性误差各步为两长度减 \(\tau\) 后的大比小。
取极限再令 \(\tau\downarrow0\) 得
\[
          C_{\mathbf L}(r/B)\le C_{\mathbf L'}(r)
                                \le C_{\mathbf L}(Br).            \tag{25}
\]
严谨做法是在右端取任意比理想值更大的固定阈值，左端取更小的固定阈值，先在三函数共同连续的点用有限计数夹逼。固定初段计数差积分除以 \(Y\) 趋零。
令阈值趋于目标，再将 \(r\) 从右趋近任意给定点，故不限于无原子的情形。

令 \(\mathbf L'=q\mathbf L\)，\(q>1\) 有理，由 (24),(25)
得 \(C_{\mathbf L}(q^3r)-C_{\mathbf L}(qr)\ge\log q\)。
取右极限得到
\[
        C_{\mathbf L}(r)=\tfrac12\log(rV)+D_{\mathbf L}(r),
           \qquad \mu_{\mathbf L}=dD_{\mathbf L}\ge0 .             \tag{26}
\]
这里的 \(\frac12 dr/r\) 来源于三根空间轴同步放大，而 \(w\) 的单位只同步放大一次。它是线性平均后的谱密度下端，没有声称单个有限盒有连续谱。

特别对 \(q>1\) 有理，简写 \(D_q=D_{(q,1,1)}\)，\(D_1=D_{(1,1,1)}\)，
\[
                      D_1(r/q)\le D_q(r)\le D_1(qr).              \tag{27}
\]
上端直接比较单位立方，下端把 \((q,1,1)\) 与 \((q,q,q)\) 比较再用 (24)。
因而 \(\mu_1,\mu_q\) 有共同的单调分位参数，使相应能量 \(u,v\) 满足
\(u/q\le v\le qu\)。为处理无限质量，只需在 \(D_1(0+)\) 与 \(D_1(+\infty)\) 之间取 Lebesgue 测度。
(27) 保证这两个端点也等于 \(D_q\) 的端点。
映射 \(z\mapsto \inf\{r:D_i(r)\ge z\}\) 的推前为 \(dD_i\)，除去零测端点即可。

## 4　由密度恢复各轴曲率

固定上面采用的 \(\mathbf L\)。在二阶导公式中用 \(w_j\) 代替 \(w_j-a_{\mathbf L}\)、把外因子 \(e^{t a_{\mathbf L}}\) 换成一，
由 (21),(22)，误差至多
\(C_h Y^{-1}\int (b(x-h){\cal L}_h(x)+b(x-h)^2)\,dx=o(1)\)。
在 \(r<\delta\) 用 \(r^2e^{-tr}\le\delta r e^{-tr}\)；
在 \(r>R\) 分出 \(e^{-tR/2}\)。因 (22)，两个尾误差一致可小。
中间由计数函数收敛得到
\[
 \partial_{tt}G(t,\mathbf L)
     =\int r^2 e^{-tr}\,d C_{\mathbf L}(r)
     =\frac1{2t^2}+\int r^2e^{-tr}\,d\mu_{\mathbf L}(r).
 \tag{28}
\]
立方处一阶导为 \(1/4\)，由 (23) 及对称性。
首指数贡献是
\(Y^{-1}\int H Z_x(\mathbf1)b(x)\,dx\le I(X)/Y\)。
在非负热能项只保留紧窗，用 \(e^b\ge1\) 后再放开窗，得到
\[
 \boxed{\quad m:=\int_0^\infty r e^{-r}\,d\mu_1(r)
                              \le c-3/4 .\quad}                  \tag{29}
\]
这里没有排除热能在 \(r\downarrow0\) 处损失质量，故只用上端。

令 \(J(\ell)=G(\ell)+\tfrac12\sum_i\log\ell_i\)，与 [BALANCE](BALANCE.md)
的实际盒差 \(J_L\) 是不同对象。则
\[
 J(e^s\ell)=J(\ell)+3s,\qquad
 J(t,1,1,1)=\tfrac34(t-1)+R(t),\quad
 R(t)=\int k_t(r)\,d\mu_1(r),
\]
\[
     k_t(r)=e^{-tr}-e^{-r}+(t-1)r e^{-r}\ge0.                       \tag{30}
\]
同一 Taylor 余项公式可以在 \((q,1,1)\) 空间用 \(\mu_q\) 代入。
对 \(0<t<1\) 另有
\[
                 R(t)\le \tfrac32\log t
                       +(t^{-3}-1)c-\tfrac34(t-1).               \tag{31}
\]
从边 \(tU\) 的立方逐次伸长三条边到 \(U\)，上行的对数费用至多
\((t^{-3}-1)b(x+\log t)\)，由 [伸盒 (20)](../physical-seed89/THREE.md) 的同一普通配分证明。
在线性平均中，\(H Z_x(t\mathbf1)\le1\)（略去固定初段），
\(e^{C b}-1=C b+O(b^2)\)，二次项积分为 \(o(Y)\)。减去 \(G(t\mathbf1)=\log t\)
再代回 (30)，即为 (31)。
