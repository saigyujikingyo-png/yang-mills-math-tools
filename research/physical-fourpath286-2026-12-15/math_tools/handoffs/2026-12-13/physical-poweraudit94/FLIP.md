# 一次关于中点的换序足以测试低窗

在 [ONE](../physical-speed94/ONE.md) 的**同一真实 \(R\) 圆**上，
只读三个时刻
\[
                         0,\qquad l-\tau,\qquad R-l-\tau .
\]
其中 \(0<l<R/2\) 离零有固定余量，\(\tau>0\) 为实际小格长，
可直接取 \(\tau=a\)。在后两张片上作一次公平换序，保留第一张。
这次被交换的两张片相隔 \(R-2l\)，
趋零的是它们关于中点的不对称量。
只需**一次试验的后验平方均值**，无需在一个物理区间内累加许多位置。

## 1　结论

令 \(Z=\operatorname{Tr} K_R\)，采用原首根归一的正转移。
记 \(\omega\) 为未交换的真实三片律，\(\omega^\top\) 为交换律。
公平位记为 \(J\)，交换后的读数为 \(Y_0\)。定义
\[
 \begin{split}
   T_*&=\mathbb E|\mathbb E[J\mid Y_0]|^2
       =\tfrac12\int\frac{(\omega-\omega^\top)^2}{\omega+\omega^\top}
       =T(l-\tau,R-2l),\\
   T_\nabla&=\sup_{\varphi}
       \frac{\left|\mathbb E_\omega[\varphi(z,y)-\varphi(z,x)]\right|^2}
              {\mathbb E_\omega|\varphi(z,y)-\varphi(z,x)|^2}
      \ \le T_* .
 \end{split}                                                         \tag{X1}
\]
\((z,x,y)\) 按上述三个实际时刻排序。\(\varphi\) 可取任意有界实函数，
\(0/0\) 按零计。不等式只用交换后读数上的条件期望和 Cauchy。

两条完整带的空臂为 \(b,d\)，都至少为 \(l\)。
\(U\) 是任意有界实联合读数，按增大 \(b\) 和等量减小 \(d\) 的方向求导。
在同一固定盒正热时迹上端下，有
\[
 \boxed{\quad
  |\partial_b\mathbb E_R U|^2
      \le\frac{1+\mathbf1_{\{d<R/2\}}}{2\tau^2}\,
               T_\nabla\,\operatorname{Var}_R(U)
                       +C_R\tau\,\|U\|_\infty^2 .\quad}             \tag{X2}
\]
常数可依赖 \(l\) 离零的固定余量。对所有 \(a\le\tau\) 足够小的实际格步成立，
没有 \(R-2l\) 作分母。允许在上述适用范围内交换两个空臂的名称。
右边还可把 \(T_\nabla\) 换成较大而直接的 \(T_*\)。

若某指定支撑相在 \((0,g)\) 有正谱，按 [ONE §6](../physical-speed94/ONE.md)
和 [WINDOW §1–4](../../2026-12-12/physical-audit84/WINDOW.md) 的输入，
有 \(c_g,C_g>0\)，在所有充分大原盒和每盒充分深的指定细化，
\[
 \boxed{\quad
     \frac{T_*}{2a^2}\ \ge\ \frac{T_\nabla}{2a^2}
             \ \ge\ c_g R^3 e^{-2gl},
                 \qquad 3\le l\le R/2-C_g,\quad l\in\mathbb Z .
           \quad}                                                  \tag{X3}
\]
同样可取每盒随细化趋零的其它实际格步 \(\tau\)，并将 \(a\) 换成 \(\tau\)。
所有的有限格时间片均取自一张真实原圆。
分母与 \(\tau^2\) 同阶，故上端检验必须保留该尺度。
单独的 \(T_*\le1\) 不提供所需的指数上端。

## 2　把一次换序写成普通核平方差

令 \(m=R-2l,\ K_\pm=K_{l\pm\tau}\)，各核按实际格时取值。
定义
\[
 W=\tfrac12(K_++K_-),\qquad Q=\frac{K_+-K_-}{2\tau},\qquad
                  \phi=\frac{\tau Q}{W}.
\]
最后为逐点比，\(|\phi|\le1\)。将 \(\phi(z,x),\phi(z,y)\) 简写为
\(\phi_x,\phi_y\)。引入有限正测度
\[
          d\Pi=Z^{-1}W(z,x) K_m(x,y) W(z,y)\,dz\,dx\,dy .
\]
\(\Pi\) 的质量无须为一。由于三条真实弧恰好闭合，
\[
       d\omega=(1-\phi_x)(1+\phi_y)\,d\Pi,\qquad
       d\omega^\top=(1+\phi_x)(1-\phi_y)\,d\Pi .
\]
记 \(\Delta=\phi_y-\phi_x,\ I=\int\Delta^2 d\Pi\)。
对称性给
\[
    \mathbb E_\omega\Delta=I,\qquad
    \mathbb E_\omega\Delta^2=I-\int \phi_x\phi_y\Delta^2\,d\Pi .      \tag{X4}
\]
此外
\[
 \begin{split}
 \frac{I}{2\tau^2}&=A-V_\tau,\\
 A&=\frac1Z\int\frac{Q(z,x)^2}{W(z,x)}\,(W K_m)(z,x)\,dz\,dx,
       \qquad V_\tau=\frac1Z\|Q K_{m/2}\|_{\rm HS}^2 .
 \end{split}                                                         \tag{X5}
\]
圆括号内及 \(Q K_{m/2}\) 用核复合。
平方的两份对角项相等，交叉项先约去分母 \(W\)，
再用 \(K_m=K_{m/2}^2\)。因原格有对径片，\(m/2=R/2-l\) 是实际格长。
令 \(V=\|K'_{R/2}\|_{\rm HS}^2/Z\)，则 \(V_\tau=V+O_R(\tau^2)\)，
因为 \(Q K_{m/2}\) 是在 \(R/2\) 的中心差商。

## 3　控制换序中的交叉误差

按 [FISHER (F8)–(F9)](../../2026-12-12/innovations62/FISHER.md)，
在 \(l\) 的固定邻域取导数包络 \(G\)，\(\|G\|_{\rm HS}\le C_R\)。
对实际格点 \(l-\tau,l+\tau\) 得
\[
   W\phi^2=\frac{(K_+-K_-)^2}{2(K_++K_-)}
           \ \le\ |\sqrt{K_+}-\sqrt{K_-}|^2\ \le\ C_R\tau^2 G .
\]
具体地，用下降方向的格点非负性和二阶 Taylor 给
\(|K'_{l-\tau}|\le C_R(\sqrt{K_- G}+aG)\)。
\(K_-\ge\tau^2G\) 时除以两平方根的和，
否则两个值都为 \(O_R(\tau^2G)\)。这里仅用 \(a\le\tau\)。
因而
\[
    \|W|\phi|\|_{\rm HS}=O_R(\tau),\quad
    \|W|\phi|^3\|_{\rm HS}\le\|W\phi^2\|_{\rm HS}=O_R(\tau^2),\quad
    \|Q^2/W\|_{\rm HS}=O_R(1).
\]
由 \(|\phi_x\phi_y|\Delta^2\le
2(|\phi_x|^3|\phi_y|+|\phi_x||\phi_y|^3)\)
和 \(\|K_m\|_{\rm op}\le1\)，(X4) 最后一项的模至多 \(C_R\tau^3\)。
只用 (X1) 中的一份差分 \(\varphi=\phi\)，得到
\[
          I^2\le T_\nabla(I+C_R\tau^3)
                    \quad\Longrightarrow\quad
             I\le T_\nabla+C_R\tau^3.                              \tag{X6}
\]
后一蕴含可分 \(I\le T_\nabla\) 和 \(I>T_\nabla\)。
因此 (X2) 甚至允许把 \(T_\nabla\) 换成这一个差分函数的 Rayleigh 商。
该函数本身用到了两个正格时间核的逐点比。
要完全避开核比，可直接用同圆的 \(T_*\)。

## 4　把平方差接回原两带

只在 \(l\) 处定义
\[
         B=\max(K_l,W),\qquad L=K_l\, Q/B ,
\]
此处均为逐点运算。由实中心差商和固定盒的谱导数界，
\[
 \|L-K'_l\|_{\rm HS}
     \le\|Q-K'_l\|_{\rm HS}+\tau^{-1}\|K_l-W\|_{\rm HS}
                         \le C_R\tau .
\]
正格上 \(|L|\le K_l/\tau\)。
对任意 \(u\ge l\) 传播这个分子，设
\(L_u=L K_{u-l},\ f_u=L_u/K_u,\ A_u=\mathbb E_{p_u}f_u^2\)，
\(p_u=K_u K_{R-u}/Z\) 为原两片律。
当 \(u=l\) 时取 \(L_l=L\)。
同一正桥条件期望给 \(A_u\) 递减，
因为分母现在正好是真实的 \(K_u\)，
\(\mathbb E[f_u(z,X_u)\mid z,X_{u'}]=f_{u'}(z,X_{u'})\) 对 \(u'\ge u\) 成立。
有
\[
 \begin{split}
   \|L_u-K'_u\|_{\rm HS}&\le C_R\tau,\qquad
                A_{R/2}\le V+C_R\tau,\\
    A_l&=\frac1Z\int\frac{K_l Q^2}{B^2} K_{R-l}
          \ \le\ \frac1Z\int\frac{Q^2}{W}K_{R-l}
          \ \le\ A+C_R\tau^2 .
 \end{split}                                                         \tag{X7}
\]
第一行由核复合的收缩及对径片平方得到。
第二行首个不等式只用 \(K_l W\le B^2\)，末步用
\(\|Q^2/W\|_{\rm HS}\le C_R\) 和
\(\|K_{R-l}-W K_m\|_{\rm HS}\le C_R\tau^2\)。
特别地 \(A_l\le C_R\)，由同一二范数界和 \(K_{R-l}\) 的二范数上端直接得出。

在两道空弧处各按其传播方向取 \(f_b,f_d\)，所有读数都在原 \(R\) 圆。
由 (X7) 替换核导数，得
\[
    \mathbb E_R f_b f_d=V+O_R(\tau),\qquad
    \partial_b\mathbb E_R U
        =\mathbb E_R[(U-\mathbb E_R U)(f_b-f_d)]
                                     +O_R(\tau)\|U\|_\infty .
\]
第一式约去两道空弧的分母，剩下两条带的真实转移，
再各换回 \(K'_b,K'_d\) 即为全长的二阶迹除以 \(Z\)。
第二式以两空臂相反移动求导，固定均值的导数为零。
任意联合读数的误差先取上确界，再将两带内完整路径积分，
两空弧用 Hilbert–Schmidt 范数，中间两带用算子范数。
所以
\[
 \begin{split}
 \mathbb E_R(f_b-f_d)^2
    &\le A_b+A_d-2V+C_R\tau\\
    &\le (1+\mathbf1_{\{d<R/2\}})(A-V_\tau)+C_R\tau\\
    &\le (1+\mathbf1_{\{d<R/2\}})T_\nabla/(2\tau^2)+C_R\tau .
 \end{split}
\]
第二行对 \(d\ge R/2\) 用 \(A_d\le A_{R/2}\)，
其余用 \(A_u\le A_l\)。结合 \(A_l\le C_R\)，
平方读数时交叉误差仍至多 \(C_R\tau\|U\|_\infty^2\)。
这就证明 (X2)。与 (D6) 相比，此处没有累加步骤，
分母修改只用于初始的配对，传播时始终用原桥条件期望。

## 5　固定相见证与适用边界

在 [SCORE §5](SCORE.md) 或 [ONE §6](../physical-speed94/ONE.md)
的同一两处布局中，空臂都可取到 \(b,d\ge l\)。
某一布局的导数信号不小于 \(c e^{-g_1 l}\)，其中 \(0<g_1<g\)。
\(l\le K\log R\) 时用同一负带内的两份副本和 \(M=(R/2)^3\) 份空间平移，
信号增至 \(c M e^{-g_1l}\)，方差至多 \(C M(1+l)^3\)。
其余位置只用单对和 \(2K(g-g_1)>3\)。
先固定 \(R\)，再取 \(\tau\) 足够小吸收所有固定布局的误差，
由 (X2) 得 (X3)。

特别地，可在任一无界盒列上各选一个合法的 \(l_R\to\infty\)。
若在这些盒的任意深指定细化上，对 \(T_*/(2a^2)\)
或 \(T_\nabla/(2a^2)\) 有上端 \(R^3\exp[-2b_0 l_R+o(l_R)]\)，
则 \(\Delta_*\ge b_0\)。这里只需一只公平位的完整后验二矩，
或 (X1) 所给受限投影的上端。把整片先压成粗报告将减小可读后验，
一般不能由压缩后的上端推出本判据。
本页没有给出真实 Wilson 原格上的这一指数上端。

## 6　导数式前的两个常数在一般正转移上都够紧

取两态正转移 \(K_t(x,y)=(1+xy e^{-t})/2\)，\(x,y=\pm1\)。
在真实有限圆上记 \(L_t=K'_t/K_t\)，
\(a_t=\mathbb E_{p_t}L_t^2,\ v=e^{-R}/(1+e^{-R})\)。
对固定 \(R,l\)，所有核逐项正且光滑。
在 (X4) 的交换后验
\(\pm(\phi_y-\phi_x)/(1-\phi_x\phi_y)\) 中逐项取极限，
\[
          \lim_{\tau\downarrow0} T_* /(2\tau^2)=a_l-v>0 .
\]
也可由 (X5) 及此时 \(\sup|\phi|=O_{R,l}(\tau)\) 得到。
取两带端片所能读到的 \(U=L_b-L_d\)，按该布局固定此函数再作相反移动。
这就是带内联合律在该点的对数导数，
\[
           \operatorname{Var}(U)=\partial_b\mathbb E_R U
                       =a_b+a_d-2v .
\]
若 \(b=d=l<R/2\)，右边正好是 \(2(a_l-v)\)，
所以 (X2) 的二臂系数不能普遍降低。
若 \(b=l\) 固定，带宽和固定，\(R\to\infty\)，则
\(d=R-l-w,\ a_d,v\to0,\ a_l\to e^{-2l}/(1-e^{-2l})>0\)，
另一系数也达到渐近等号。因 \(T_\nabla\le T_*\)，
这两个对照也适用于 \(T_\nabla\) 的版本。
这里先细化后放大盒，且只检验一般正转移的常数。
