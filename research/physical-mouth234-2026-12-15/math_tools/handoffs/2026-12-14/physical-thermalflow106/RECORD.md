# 立方盒的换轴熵与分段热秩上端

取 [STAR §2](STAR.md) 的 \(u^3\)，时间单位 \(u/2\)，\(x=\log(u/u_0)\)。下文把该页 (32)、(33) 的 \(850\) 同时降至 **36**。不用任何额外紧性、单谱分量选择或低温输入。先写结论
\[
 \boxed{\quad
   (\log X)'\le6\log X,\qquad
   \log\log\big(3+\max_{0\le x\le Y}X(x)\big)
             \ \le\ 36\int_0^Y\delta(x)\,dx+C_0 .
 \quad}                                                           \tag{41}
\]
第一式左端在原作用上就是 \(-2C_2\)，按 [PROJECTION (17)](../physical-masslower105/PROJECTION.md) 用局部平均后取极限。第二式控制到达新高度的总成本。故无共同正隙时必有
\[
 \begin{split}
  \int_0^Y\delta&\ge \tfrac1{36}\log\log Y-O(1),\\
  \lim_{\rm orig}\sup_{0\le z\le Y}
       \int_0^z (\theta\delta_{\rm raw}-3C_{3/2,\rm raw})\,dx
     &\ge\log Y+(\theta/36-1)\log\log Y-O_\theta(1).
 \end{split}                                                       \tag{42}
\]
后两条只须用 (41) 替换 [STAR §4](STAR.md) 最后的同一步。特别 \(\theta=37\) 的有符号单星费用沿一列不超过 \(\log Y+O(1)\) 就够。这里没有验证该输入。

## 1　单星差的精确熵式

记 \(h=\log X,\ s=\log K_1=h-d,\ l=\log K_2=h-2d\)。本页 \(l\) 为实表对数迹。以 \(Z_1\) 的任一长边为时间，所得空间是 \((u/2,u,u)\)。记它在时间 \(u\) 的首根归一对数迹、热概率 Shannon 熵为 \(s_\perp,H_\perp\)。两者都非负。直接有
\[
 \boxed{\quad
  h'=6h-2(M_1-d)-8(d-M_2)-6H_\perp .
 \quad}                                                           \tag{43}
\]
确实，普通对数配分沿一根轴的对数长度导数是该对数配分减该方向的热熵。每根轴都用同一全无限体积减法。于是 \((\log Z_1)'=4\log Z_1-(s+M_1)-3H_\perp\)，
\((\log Z_2)'=4\log Z_2-4(l+2M_2)\)。按 \(2: -1\) 相加即为 (43)，而 \(M_1\ge d\ge M_2\) 由时间凸性。此式中的三个扣除项均有确定方向。只验第一式，可停在这里。

## 2　不能把每个能级的首根漂移分别放大

用 [有序根 (R2)](../../2026-12-12/physical-thermal85/ROOTS.md) 和 [换轴 (X1)](../../2026-12-12/physical-thermal85/RECTANGLES.md)。令
\[
    g(v)=v u^2[P(\infty,v,u,u)-P(\infty,\infty,u,u)],\qquad
    A=u g(u/2),\quad D=u g(u).
\]
则 \(0\le D\le A,\ A-D/2=s-s_\perp\)。几乎处处存在与编号无关的实数 \(\chi\) 满足
\[
 \begin{split}
   |\omega_i'-\omega_i+\chi|&\le6\omega_i+3(A-D),\\
                l'&=3D+2\chi-8M_2 .
 \end{split}                                                       \tag{44}
\]
第二式中的 \(\chi\) 必须用**同一个**。

**证明。** 固定所有有限能量编号的有序根及 \(b\) 都可微的 \(x\)。逐轴把 \(u^3\) 伸到 \((u e^z)^3\)，\(z>0\)。第 \(k\) 次改变的边从 \(u\) 到 \(u e^z\)，另外两边记为 \(Y_1,Y_2\)，是 \(u\) 或 \(u e^z\)。以 \(Y_1,Y_2\) 代替 \(g(v)\) 里的最后两边及其横面积 \(u^2\)，记为 \(g_k(v)\)。前后同一序号的物理能量记作 \(E_{k-1,i},E_{k,i}\)。在 (R2) 取左端 \(u/2\)，倍率 \(R=2e^z-1\)，得
\[
 \left|E_{k,i}-E_{k-1,i}+g_k(u)-g_k(ue^z)\right|
 \le(R-1)[E_{k-1,i}+g_k(u/2)-g_k(u)].
\]
相加并乘 \(u/(2z)\)。其中公共量
\[
 \chi_z=\frac{u}{2z}\sum_k[g_k(u)-g_k(ue^z)]
              \ \longrightarrow\ \frac{4b-b'-3D}{2}=:\chi .
\]
展开 \(g_k\)，三次压强差逐项相消，留下 \(u^4[P(\infty,u,u,u)-P(\infty,ue^z,ue^z,ue^z)]/(2z)\)。各面积倍率 \(1+O(z)\) 只乘趋零的压强差。另有三次边长改变的显式因子，各贡献 \(-D/2\)。计入时间单位自身的导数即得 (44) 首式。再用 [STAR (26)](STAR.md) 的 \(l'=4(b-2M_2)-b'\) 即得第二式。局部可微及逐项弱微分沿用该页的理由。

令 \(p_i=y_i/X,\ y_i=e^{d-\omega_i},\ v_i=(-\log y_i)_+\)。写
\(r=\mathbb E_p (1-y)_+=\mathbb E_p(y-1)_+\)，\(H_-=\mathbb E_p v\)。于是
\[
 \begin{split}
   (\log y_i)'&\le h'/2+6h-5\log y_i ,\\
           h'/2&\le\min(3h,\ 9hr+5H_-) .
 \end{split}                                                       \tag{45}
\]
确实 \(d'=(h'-l')/2\)。在 \(d'-\omega_i'\) 中用 (44) 消去 \(\chi\)，得到
\(h'/2+4M_2+5d+3(A-D)-3D/2-5\log y_i\)。因 \(9d+3s\le6h\) 得第一式。第二式先用 (43)。再写
\[
 h'/2=\mathbb E_p (y-1)(\omega'+\chi).
\]
在 \(y\ge1\) 处用上端 \(7d+3s\)，在 \(y<1\) 处用下端 \(-5d-5v-3s\)。得 \((12d+6s)r+5H_-\)，其中 \(12d+6s\le9h\)。只用第一式及 \(h'/2\le3h\) 足以在后文得到系数 54。要保留 36，还须控制 \(H_-\) 与 \(r\)。

## 3　按热秩高度分段

取大整数 \(j\)，在 \(x\ge0\) 第一次达到 \(X=e^{j^2}\) 前，从最后一次达到 \(e^{(j-1)^2}\) 起取闭段 \(I_j\)。没有达到就不建这段。对充分大的 \(j\)，初段 \([-\log2,0]\) 的最大热秩小于 \(e^{(j-1)^2}\)。在 \(I_j\) 内
\[
   L=j^2,\qquad (j-1)^2\le h\le L,\qquad \log K_{5/6}\le(343/125)L
\]
末式用 [STAR §4](STAR.md) 三次伸轴。这里 \(L\) 是本段的常数。以下所有大 \(O\) 常数与段号无关。记
\[
   g_i=(1-\sqrt{y_i})_+^2,\quad
   q=\mathbb E_p g_i,\qquad
   W=\mathbb E_p\!\left[g_i\frac{j}{j+v_i}\right],\qquad
   0\le W\le q\le\delta
\]
最后一步是 [STAR (30)](STAR.md)。对 \(t>0\)，
\[
 \Pr_p(v_i\ge t)\le e^{-t/6} k^{5/6} K_{5/6}/X
       \le \exp[-t/6+(343/125)L-(7/12)h].
\]
首步用 \(y_i=y_i^{5/6}y_i^{1/6}\)，第二步用 \(k\le\sqrt X\)。因 \(13/6-343/125+7/12=3/500\)，在 \(13L\) 以后的尾概率和尾积分都是 \(O(e^{-3L/1000})\)。当 \(v\le13L\) 时，\(v(1-g_i)\) 一致有界，\(vg_i\le(j+13L)g_i v/(j+v)\)。故
\[
 H_-\le(j+13L)(q-W)+O(1),\qquad
 \frac{h'}{2L}\le\min\{3,9r+66(q-W)\}+O(1/L).                     \tag{46}
\]
这里 \(5(j+13L)\le66L\) 对 \(j\ge5\) 成立。

段上用固定函数
\[
 f(y)=\int_0^{\min(y,1)}(1-\sqrt z)^2 \frac{j}{j-\log z}\,dz,
                 \qquad T=\sum_i f(y_i).
\]
用 (45) 逐项弱微分，完全保留小权重的通量。得到
\[
 \begin{split}
 \frac{T'}{XL}&\le [6+\min\{3,9r+66(q-W)\}]W+O(q/j),\\
                 \frac{(1-q)^2}{6}+W-O(1/j)&\le T/X\le 1 .
 \end{split}                                                       \tag{47}
\]
第一式的额外项中 \(5j(q-W)/L\le5q/j\)。没有在 \(q\) 极小时仍逐点支付常误差。

为证下端，去掉积分中的 \(j/(j-\log z)\) 得 \(f_\infty\)。在 \(y\le1\) 把倍率移到 \(z=y\) 的损失至多 \(y/j\)，因 \(\int_0^y\log(y/z)\,dz=y\)。再用
\[
 f_\infty(y)/y-(1-\sqrt y)^2=\tfrac23\sqrt y-\tfrac12 y
\]
及 \(\sqrt y\,|\log y|\) 有界。在 \(y>1\) 直接用 \(1/j\) 上控损失。所以
\[
   f(y_i)\ge f_\infty(y_i)-y_i g_i v_i/(j+v_i)-O(y_i/j).
\]
按 [STAR §4](STAR.md) 的恒等式求和后，有
\[
 \frac1X\sum_i f_\infty(y_i)=\frac16+\frac23q+
            \frac1{6X}\sum_i(y_i-1)_+^2
     \ \ge\ \frac16+\frac23 q+\frac16r^2 .
\]
末项用 Cauchy 和 \(\sum_i y_i^2=X\)，而 \(r\ge q\)。减去 \(q-W+O(1/j)\) 得 (47)。

## 4　大热权的余量补偿小热权

需要的纯数值不等式为
\[
   [1+\min\{1/2,\tfrac32r+11(q-W)\}]W
                 \le \delta\,[(1-q)^2+6W].                         \tag{48}
\]
在 \(W=0\) 时显然。令 \(w=W/q>0,\ B=1+4q+q^2\)。将右端除以 \(W\) 得
\[
  \frac{\delta}{q}\left[B+(1-q)^2(1/w-1)\right].
\]
若 \(q\ge1/8\) 或 \(\delta\ge3q/2\) 已至少为 \(3/2\)。其余情形，置
\(z^2=\mathbb E_p(\sqrt y-1)_+^2\)。由
\(q+z^2=2(1-\sqrt{1-\delta})\) 得 \(\delta=q+z^2-(q+z^2)^2/4,\ z^2<1/5\)，又 \(r\le2z+z^2\)。这里 \(z\ge0\)。于是
\[
 \begin{aligned}
 B\delta-q\big[1+\tfrac32r\big]
 &\ge (15/4-q^2/4)q^2-3qz
       +[B(1-q/2-z^2/4)-3q/2]z^2\\
 &\ge (37/10)q^2-3qz+(19/20)z^2
 \ge q^2.
 \end{aligned}
\]
中间一步用 \(B\ge1+4q\)，最后一步配方。还需支付 \(11(q-W)\)。有
\[
  11q(1-w)-(1-q)^2(1/w-1)
      \le(\sqrt{11q}-(1-q))_+^2\le q .
\]
前一步在 \(0<w\le1\) 上取最大，后一步用
\((1-q)/\sqrt q\ge7/\sqrt8>\sqrt{11}-1\)。合并即证 (48)。

## 5　过段与累积

置 \(Z_*=\max(T,X/12)\)。当 \(T\) 活跃时，由 (47)、(48) 有
\[
         (\log Z_*)'\le (36+O(1/j))j^2\delta .
\]
当 \(X/12\) 活跃时，(47) 迫使 \(q\ge1/6\) 于充分大的 \(j\)。于是用 (43) 得同一上端。等值集导数几乎处处相同。因 \(1/12\le Z_*/X\le1\)，
\[
    \int_{I_j}\delta\ge
    \frac{2j-1-\log12}{(36+O(1/j))j^2}
                         \ge\frac2{36j}-O(j^{-2}).                  \tag{49}
\]
各 \(I_j\) 的内部不交。加到
\(\lfloor\sqrt{\log\max_{[0,Y]}X}\rfloor\) 为止，误差可和，恰得 (41)。每段可以重选一次权重，端点的固定损失除以 \(j^2\) 已可和。各段均在取出的同一实表上，未重新选择裸格或极限。

**核查要点。** 分开取绝对值会丢掉 (44) 的抵消。若把 (46) 中的 \(q-W\) 换成 \(q\)，就失去 (48) 在 \(W\) 接近 \(q\) 时的余量。用 \(q\le\delta\) 直接替换 \(q\) 同样不足以得到 36，因为 (48) 还用了 \(\delta-q\) 对大于一的热权的控制。

## 6　直接回到同一原作用星形差

对任意固定 \(t>1\)，记 \(H_t=(t\log Z_1-\log Z_t)/(t-1)\) 为 Rényi 熵。这一记号区别于 (43) 中旋转后的 Shannon 熵。以 \(M_\perp=H_\perp-s_\perp\) 表示旋转后的无量纲平均能量，则同一证明给
\[
 \boxed{\quad
  -5M_t-M_1-3M_\perp+3D
      \le -C_t
      \le 6(s+M_t)-(M_1-M_t)-3(H_\perp+s_\perp)
      \le 6H_t .
 \quad}                                                           \tag{50}
\]
其中整数及对齐的有理时长，\(C_t\) 都是 [STAR (24)](STAR.md) 的同一星形差，先按 (17) 读局部平均。实 \(t\) 按熵导数连续延拓。具体地，
\[
   -C_t=\frac{t-1}{t}H_t'
       =s'+\langle\omega'\rangle_t
       =3s-3H_\perp+\tfrac32D-M_1+\langle\omega'+\chi\rangle_t .
\]
最后一步把 (43)、(44) 代入 \(s'=(h'+l')/2\)。用 (44) 的两边及 \(A-D/2=s-s_\perp\) 得 (50)。热时长凸性给
\(M_t\le (s-\log K_t)/(t-1)=H_t-s\) 及 \(M_t\le M_1\)。上端也可用 \(6H_t\) 直接放宽为 \(6H_t-(M_1-M_t)\)。式中 \(-C_t\) 的符号对应较短圆减较长圆的面作用。在 \(t=2\) 用 (43) 的精确结果更强。

尤其令 \(A_0(Y)=\int_0^Y\delta,\ H_{3/2}=\log(X/Q)\)，则有与 \(Y\) 无关的常数使
\[
 \boxed{\quad
 \begin{split}
 H_{3/2}(0)+\lim_{\rm orig}\sup_{0\le z\le Y}
               \int_0^z -3C_{3/2,\rm raw}(x)\,dx
   &=\max_{0\le z\le Y}H_{3/2}(z)\\
   &\le \min\{C_1 e^{36A_0(Y)},\ C_2+\tfrac32G(Y)\}.
 \end{split}
 \quad}                                                           \tag{51}
\]
确实，\(H_{3/2}=s+2(s-\log K_{3/2})\le s+2d\le3h/2\)。先在每个固定紧段用端点的联合收敛，再用 (41) 和 [STAR (34)](STAR.md)。因此 (42) 左边定义的有符号费用有实际的上端，将 (51) 右边加 \(\theta A_0(Y)\) 再减 \(H_{3/2}(0)\) 即可。这里 \(A_0\) 只用三个普通时长的相对误差，\(G\) 另含绝对误差的对数权。若热表沿尺度不变而 \(Q<1\)，(51) 左边有界，\(\theta A_0\) 仍可线性增长。实际冷端需另付的这一项不能从单星差小直接删去。
