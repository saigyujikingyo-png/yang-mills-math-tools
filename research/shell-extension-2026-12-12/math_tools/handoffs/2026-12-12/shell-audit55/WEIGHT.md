# 带显式峰值下限的原格 \(2\pi^2\) 排除

设定及 \(F,u,A,D,H,Q\) 见 [DIFFUSE](../shell-extension/DIFFUSE.md)。这里只用其中 (2)–(11) 和四维尖锐 Sobolev，不用局部极限、连接紧性或 [BUBBLE](../shell-extension/BUBBLE.md) 的结论。记
\[
           E=\sum u^2=2S,\quad c=4\sqrt{2/3},\quad K_4=4\pi\sqrt6/3 .
\]
若 \(0<A\le10^{-8}\)，则任意 \(0\le t<1\) 都有
\[
  K_4\le \frac{2c(1-t/2)^2}{3-2t}\sqrt E+
   1600\left[(3350 A^{1/4}+40 A^{(1-t)/8})E+110 A^{1/2}\sqrt E\right].       \tag{1}
\]
故沿 \(A\to0\) 的驻点列，先固定 \(t<1\)，再令 \(t\uparrow1\) 得 \(\liminf S\ge2\pi^2\)。更具体，给定 \(0<M<2\pi^2\)，取
\[
 \gamma=\min\{1,\sqrt{(2\pi/\sqrt{2M}-1)/2}\},\quad
 \Delta_M=K_4-\frac c2\left(1+\frac{\gamma^2}{1+2\gamma}\right)\sqrt{2M}>0,
 \quad B_M=1600(3390\cdot2M+110\sqrt{2M}).
\]
代 \(t=1-\gamma\) 得
\[
               0<S\le M\quad\Longrightarrow\quad
               A>\min\{10^{-8},(\Delta_M/(2B_M))^{8/\gamma}\}.       \tag{2}
\]
该数值在 \(M\) 接近门槛时很小。若只需 \(M=12\pi^2/11\)，[核验稿第 2 节](README.md) 的 \(10^{-7}/\sqrt6\) 更好。

## 1　控制无权三次损失

设 \(0<A\le10^{-8}\)。因 \(I\le AE,\ Q\le A^2 E\)，由 DIFFUSE (7)–(8)
\[
                       D\le4AE,\qquad H\le2400 A^2 E.                \tag{3}
\]
在六分量场上按各自端差使用 \(T_i\)。写 \(Z_i=(T_i-I)F,\ B_i=\sum_x|Z_i(x)|^4\)，故 \(D=\sum_{x,i}|Z_i|^2\)。有
\[
           B_i=\langle F,(T_i^*-I)(|Z_i|^2 Z_i)\rangle
                         \le3 A\sqrt{B_i}\|L_iF\|_2.
\]
确实输运同时保各分量范数及总范数，\((T_i^*-I) Z_i=L_iF\)，并且
\[
       \big||z|^2z-|w|^2w\big|\le \tfrac32(|z|^2+|w|^2)|z-w|
\]
由三角不等式。由于 \(\sum_i\|L_iF\|_2^2\le H\)，
\[
             T:=\sum_{x,i}|Z_i(x)|^3
                    \le 3 A\sqrt{DH}\le300 A^{5/2} E.               \tag{4}
\]

## 2　两端取平均的加权 Kato 估计

令 \(\varepsilon=A^{9/8}\)。暂允许 \(0\le t\le1\)，定义
\[
  w_t(s)=(s^2+\varepsilon^2)^{-t/2},\quad
  v_t=u\sqrt{w_t(u)},\quad
  K_t=\sum_{x,i}\overline w_{t,i}(x)|u(x+i)-u(x)|^2,\quad
  D_t=\sum_{x,i}\overline w_{t,i}(x)|Z_i(x)|^2.
\]
横线表示边两端权的算术平均。简写 \(w=w_t(u)\)。有 \(\|w_t'\|_\infty\le\tfrac12\varepsilon^{-t-1}\)。先把每条边的权换成较大模长端的权，所得记 \(K_t^-\)。有
\[
                   0\le K_t-K_t^-\le\tfrac14\varepsilon^{-t-1}T .
\]
在 DIFFUSE 第 3 节的端点支撑线证明中，各点乘 \(\sqrt w\)。中心差 \(J\) 满足 \(\|\sqrt w J\|_2^2\le D_t\)，因为前后两份差分的平均平方逐边给出恰好两端平均权。交核投影、返回路及损失的误差统一乘 \(\varepsilon^{-t/2}\)，故
\[
 \begin{split}
   \sqrt{K_t^-}
    &\le \sqrt{2/3}\sqrt{D_t}
           +\varepsilon^{-t/2}(2\sqrt H+4A\sqrt D+\sqrt{2Q})\\
    &\le \sqrt{2/3}\sqrt{D_t}+110\varepsilon^{-t/2}A\sqrt E.
 \end{split}
\]
再用 \(D_t\le4\varepsilon^{-t}AE\) 平方。因 \(440+12100\sqrt A<500\)，放宽常数可写成
\[
            3K_t\le 2D_t+
          (1500\varepsilon^{-t} A^{3/2}
                         +450\varepsilon^{-t-1}A^{5/2})E.             \tag{5}
\]
权只跟随计费的端点，未把它从一个格点无损移到另一个格点。

## 3　用平衡方程获得主系数

模平方公式乘以 \(w\) 后得
\[
       2D_t=2\langle w F, LF\rangle
                  -\langle\nabla^0 w,\nabla^0(u^2)\rangle.           \tag{6}
\]
当 \(t>0\) 时，可将 \(w\) 减去常数 \(w_t(0)\) 作分部积分，因为 \(w-w_t(0)\in\ell^2,\ \sum L^0(u^2)=0\)。沿两端 \(0\le a<b\) 的边，除以 \((b-a)^2\) 后的第二项是
\[
   t\fint_a^b w_t(s)\frac{s(a+b)}{s^2+\varepsilon^2}\,ds
     \le 2t\,\frac{w_t(a)+w_t(b)}2+\varepsilon^{-t-1}(b-a).
\]
这里 \(a+b\le2s+b-a,\ s/(s^2+\varepsilon^2)\le1/(2\varepsilon)\)，且积分平均的权与两端均值之差不超过 \(\varepsilon^{-t-1}(b-a)/4\)。故第二项至多 \(2t K_t+\varepsilon^{-t-1}T\)。

由平衡方程 \(LF=db-WF\)，有
\[
       |\langle wF,db\rangle|
          \le \sqrt3\,\varepsilon^{-t}\sqrt D\sqrt{6Q}
          \le9\varepsilon^{-t} A^{3/2} E .
\]
这是因为 \(z\mapsto w_t(|z|)z\) 为径向映射，各方向导数的算子范数至多 \(\varepsilon^{-t}\)，与等距输运可交换。取 \(d^*(wF)\) 时只用后差分量，收缩算子范数为 \(\sqrt3\)。再按 DIFFUSE (7) 在外层点固定 \(w\)，只移另两个因子，有
\[
         |\langle wF,WF\rangle|
              \le c\sum u v_t^2+192\varepsilon^{-t}\sqrt{DQ}
              \le c\sum u v_t^2+384\varepsilon^{-t} A^{3/2} E .
\]
联立 (4)–(6)，余项不超过
\((2286\varepsilon^{-t} A^{3/2}+750\varepsilon^{-t-1} A^{5/2})E\)。
两项都含 \(A^{1-t+1/4}\)，得到
\[
             (3-2t)K_t\le 2c\sum u v_t^2+3200 A^{1-t+1/4}E.
                                                                         \tag{7}
\]
由 \(uv_t^2\le A^{1-t}u^2\) 和 \(A\le10^{-8}\) 得 \(K_t\le40 A^{1-t}E\)，特别是 \(K_1\le40 E\)。

## 4　实际标量梯度及插值

记 \(a_t=1-t/2\)，定义 \(v_t(s)=s\sqrt{w_t(s)}\)。一维导数满足
\[
    (v_t'(s))^2=w_t(s)
          \left(1-\frac{t}{2}\frac{s^2}{s^2+\varepsilon^2}\right)^2
      \le a_t^2 w_t(s)+\varepsilon^{1-t}w_1(s).
\]
确实平方括号超过 \(a_t^2\) 的部分不大于 \(\varepsilon^2/(s^2+\varepsilon^2)\)，乘 \(w_t(s)\) 后即得第二项。沿每条边作 Jensen，把两种权的积分平均替换成端点均值，最多付 \(\varepsilon^{-t-1}T/2\)。所以
\[
 \begin{split}
 \|\nabla^0 v_t\|_2^2
  &\le a_t^2 K_t+\varepsilon^{1-t} K_1+\varepsilon^{-t-1}T/2\\
  &\le \frac{2c a_t^2}{3-2t}\sum u v_t^2+
              A^{1-t}(3350 A^{1/4}+40 A^{(1-t)/8})E.                 \tag{8}
 \end{split}
\]
粗估用 \((v_t')^2\le w_t\) 单独给 \(\|\nabla^0v_t\|_2^2\le41 A^{1-t}E\)。因 \(v_t^2\le A^{2-t}\)，DIFFUSE (11) 的插值损失至多 \(82 A^{3-2t}E\)。用尖锐 Sobolev、\(K_4\sqrt{82}<110\) 及 Hölder，
\[
 \left(K_4-\frac{2c a_t^2}{3-2t}\sqrt E\right)\|v_t\|_4^2
 \le A^{1-t}[(3350A^{1/4}+40A^{(1-t)/8})E+110 A^{1/2}\sqrt E].      \tag{9}
\]

## 5　峰值不会消失

逐点 \(|b_j|\le3A^2,\ |(db)_{ij}|\le12 A^2,\ |(WF)_{ij}|\le8A^2\)。故 \(|LF|\le20\sqrt6 A^2\)，\(L^0 u^2\le100 A^3\)。取 \(u\) 达最大值的点，作原格八邻简单随机游走，走 \(m=\lfloor 1/(50A)\rfloor\) 步。由 \(L^0=8(I-P)\)，期末模平方的期望至少 \(3A^2/4\)，故 \(\Pr(u(X_m)\ge A/2)\ge2/3\)。[核验稿第 4 节](README.md) 的热核上端小于 \(5/m^2\)，于是至少 \(2m^2/15\) 个点有 \(u\ge A/2\)。在这些点 \(v_t^2\ge A^{2-t}/(4\sqrt2)\)，且 \(m\ge1/(100A)\)。综上
\[
                   \|v_t\|_4^2\ge A^{1-t}/(400\sqrt{15})
                                           > A^{1-t}/1600 .
\]
代入 (9) 得 (1)。若 (9) 左侧括号非正，(1) 也直接成立。
