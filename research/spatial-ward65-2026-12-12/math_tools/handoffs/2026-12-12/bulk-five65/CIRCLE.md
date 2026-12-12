# 真实热圆上外移一张缝的方差及共同重抽度量

令原 Wilson 圆长 \(L=2R\)，空间与原裸耦合固定。这里讨论三个可以用同一格步实现的圆，未预设真空起步。\(K_v=e^{-vH}\) 表除去顶特征值后正半定的转移，\(Z_v=\operatorname{Tr}K_v,\ S(v)=\log Z_v\)。仅在正整格步长取实际核。记
\[
     0<d<R,\quad
     J=S(L-2d)+S(L+2d)-2S(L)=J_L(L-2d),\qquad
          h=K_R/\sqrt{Z_L}.
\]
\(X_t\) 表真实圆的一张完整空间片，含全部原群链接。取两张对径片的实或有限维 Euclidean 读数 \(f=f(X_0,X_R)\)，\(|f|\le M\)，\(A=f h\)，则 \(\|f\|_{L^2(\mathrm{圆})}=\|A\|_2\)，后者用两张片的乘积概率 Haar。\(K_v\) 作用在第一变量。

## 1　共同条件律与精确压力差

将第一张缝移至 \(X_d=x'\)，第二张保持 \(X_R=y\)。在长 \(L\) 的原圆上，给定这两张片后，旧片 \(X_0=x\) 的条件核为
\[
     \mathcal B(dx\mid x',y)
            = \frac{K_d(x',x)K_R(x,y)}{K_{R+d}(x',y)}\,dx,\qquad
       g(x',y)=E_{\mathcal B} f(x,y)=\frac{K_d A}{K_d h}(x',y).
\]
写 \(V(x',y)=\operatorname{Var}_{\mathcal B} f(x,y)\)。真实移缝对的密度为 \(p\)，而在长 \(L+2d\) 的圆上取对径片的密度为 \(q\)。有
\[
 \boxed{\quad
    p=\frac{K_{R-d}K_{R+d}}{Z_L},\quad
    q=\frac{K_{R+d}^2}{Z_{L+2d}},\qquad
                      \chi^2(p\Vert q)=e^J-1 .
 \quad}                                                            \tag{599}
\]
此处核相乘与平方皆逐点。将 \(p^2/q\) 积分即证。较长的圆上，固定对径 \(x',y\) 后的两臂条件独立，每臂从 \(x'\) 走 \(d\) 后的片恰按同一 \(\mathcal B\) 分布。因此
\[
 \begin{split}
     D_d(f)&=E_p V=E_L\operatorname{Var}(f\mid X_d,X_R),\\
     \mathcal E_d(f)&=E_q V\\
       &=\frac12 E_{L+2d}\,
          |f(X_{-d},X_{R+d})-f(X_d,X_{R+d})|^2                     \\
       &=\frac{Z_L}{2Z_{L+2d}}\int K_{2d}(x,z)h(x,y)h(z,y)
                       |f(x,y)-f(z,y)|^2\,dx\,dy\,dz .
 \end{split}                                                       \tag{600}
\]
两份短弧在 \(x'\) 处相接，其余弧长皆为 \(R\)。这些是同一条长圆上两次近时读数，保留同一张远片。式 (599) 的方向正是比较这两个方差所需的方向。由 \(0\le V\le M^2\)
\[
 \begin{split}
     |D_d(f)-\mathcal E_d(f)|
        &\le\sqrt{(e^J-1)\,\mathcal E_d(f)(M^2-\mathcal E_d(f))},\\
        D_d(f)&\le (1+\eta)\mathcal E_d(f)
                            +\frac{M^2}{4\eta}(e^J-1)
                  \quad(\eta>0).
 \end{split}                                                       \tag{601}
\]
先将 \(V\) 减去 \(E_q V\)，对 \(p/q-1\) 用 Cauchy，再用实数平方不等式。在 \(J=O(d^2)\) 时，固定 \(\eta\) 的后一笔为 \(O(M^2 d^2)\)。若令 \(\eta\to0\)，应保留显示的分母。对平方范数之和有固定上端的一组读数，可整体用一次 (601)。

另有直接谱式。令
\[
       E_+(d)=\frac{S(L)-S(L+2d)}{2d},\qquad
           R_d=e^{d E_+(d)}K_d .
\]
则有
\[
 \left|D_d(f)-\langle A,(I-R_d^2)A\rangle\right|
                      \le\tfrac12 M^2\sqrt{e^J-1}.                 \tag{602}
\]
确实 \(\|R_d A\|^2=E_q|g|^2\)，而 \(\|A\|^2-D_d(f)=E_p|g|^2\)，用 (599) 及 \(\operatorname{Var}_q(|g|^2)\le M^4/4\)。若 \(|f|\) 是常数，(600) 的 \(\mathcal E_d(f)\) 正好等于 \(\langle A,(I-R_d^2)A\rangle\)，可用 (601) 的较小误差。对任意 \(f\)，恒等式为
\[
       \mathcal E_d(f)
         =\langle A,(I-R_d^2)A\rangle
                    -\langle |f|^2 h,(I-R_d^2)h\rangle .
\]
第二项保留了真实热边缘的修正，不能因 \(h\) 是归一化的核就删去。给 \(S\) 加上任何来自共同转移归一的线性项时 \(H-E_+(d)\) 不变，\(J\) 还消去公共常数。这里没有假设裸配分或顶特征值相对不同空间大小的关系。

## 2　同一个实际原更新对两类读数都适用

现在 \(L\) 取真实 Run 的原时间周长，\(R/\varepsilon\) 为整数，\(d_s=(s+1)\varepsilon<R/2\)。使用 [REFRESH (595)](REFRESH.md) 的同一批更新。按每一尺度的完整颜色 \(c\) 分组，包含 (595) 证明所作的第二次着色。每色内，\(Q_D\) 相互对易。事实上不共用任何原面，且同组的检查在其他成功盒作验收重抽后不变。该盒仍为成功，重置成 \(A^{\rm log}=0\) 后配置只差内部规范变换。其他盒的壳规范没有改动，失败盒也不被变动。不同组在该颜色中检查邻域不交。于是每色
\[
    R_{s,c}^{\rm upd}=\prod_{D\in c}Q_D,\qquad
     0\preceq I-R_{s,c}^{\rm upd}\preceq\sum_{D\in c}(I-Q_D)
\]
为同时重抽及其投影亏量。若需要规范共轭平均，对整份颜色乘积作平均。先在未平均的投影上证明下述各式。

对 \(f(X_0,X_R)\) 只保留可能直接改变两缝的盒，其余投影在 \(f\) 上为恒等。同一盒不可能碰到两缝。将乘积分成两类，由对易性，整色投影亏量至多两类亏量之和。碰第一缝的所有盒均不变动 \(X_{d_s},X_R\)。所以其投影像包含全部关于这对片的函数，将 \(f\) 投影到这一较小空间得到上端 \(D_{d_s}(f)\)。另一类用交换后的 \(f^{\rm op}(x,y)=f(y,x)\) 和整圆平移。于是每色
\[
       \langle f,(I-R_{s,c}^{\rm upd}) f\rangle
                    \le D_{d_s}(f)+D_{d_s}(f^{\rm op}).           \tag{603}
\]
这一步刻意使用了同时重抽。若把左侧改成各盒亏量之和，对联合依赖许多盒的函数并无同样结论。例如对独立公平符号的全乘积，更新任一符号的亏量均为一，同时更新的亏量仍为一。

取固定 \(\theta>0\)，定义同一实际原圆上的正算子
\[
       \mathcal G_\theta
         =\sum_{s\le T,\ s=2^j,\ j\ge0}
                 \frac{(s/T)^\theta}{s\varepsilon}
                       \sum_c (I-R_{s,c}^{\rm upd}).
\]
对任意实际末读数 \(F\in L^2([W])\)，及任意上述有界两缝 \(f\)，有
\[
 \boxed{\begin{split}
 \langle\mathcal P F,\mathcal G_\theta\mathcal P F\rangle
     &\le \frac C{T\varepsilon}E\operatorname{Var}(F\mid U),\\
 \langle f,\mathcal G_\theta f\rangle
     &\le C\sum_{s}
      \frac{(s/T)^\theta}{s\varepsilon}
       \left[\mathcal E_{d_s}(f)+\mathcal E_{d_s}(f^{\rm op})
                         + M^2(e^{J_L(L-2d_s)}-1)\right] .
 \end{split}}                                                      \tag{604}
\]
由 (595)、(601)、(603) 及固定总颜色数得到。允许对整个格划分作平移平均。对规范不变的 \(f\) 可作上面的规范共轭平均。若 \(J_L(L-2d)\le C_0 d^2\)，在 (604) 第二行中其全部费用至多 \(C M^2 C_0 T\varepsilon\)，只要求 \(C_0(T\varepsilon)^2\le1\)。

也可用 (602)。若 \(A\) 在任一变量中的相对谱二次型满足
\[
  \langle A,(H_i-E_+(d_s))A\rangle\le E_*\|A\|^2
                     \quad(i=1,2)
\]
并有上述 \(J\) 估计，则 (603) 和 \(1-e^{-u}\le u\) 给
\(\langle f,\mathcal G_\theta f\rangle
 \le C_\theta(E_*\|f\|^2+M^2\sqrt{C_0})\) 对 \(E_*\ge0\) 成立。若 \(|f|\) 恒定，后一项可改为 \(M^2 C_0 T\varepsilon\)。这里 \(\sum_s(s/T)^\theta\) 有一致上界。所有对应的 \(L\pm2d_s\) 均只需真实 Wilson 核，无须延伸十月 Run 的历史。

## 3　平稳单片核对及缺口

在 [DYNAMICS §2](DYNAMICS.md) 的平稳极限中，对只读 \(X_0\) 的 \(f\) 另有简式。任意固定原空间体积和格距，把各有限个更新放在包含相应 \(C K T\) 邻域的窗口，只取碰第 0 缝的那一批盒。用同一局部条件原律，(603) 的右端可改成
\[
          E_\infty\operatorname{Var}(f(X_0)\mid X_{d_s})
                =\langle f,(I-P_{2d_s})f\rangle
                \le 2d_s\langle f,H_{\rm vac}f\rangle .
\]
其中 \(H_{\rm vac}\) 为平稳 Doob 转移生成元。可从长圆局部极限验证更新保持平稳真实律，或先对有界窗口函数用条件原作用，再取极限及 \(L^2\) 闭包。因此上述加权和的平稳单片上端为 \(C_\theta\langle f,H_{\rm vac}f\rangle\)。这里没有把有限物理圆的起步律设为平稳真空。

(604) 的两行都是上端。即使它们共享相同的真实原更新，也不能据此把两个右端互相比较。后续若试从重抽推出正质量，仍须控制验收失效处和未被这些更新充分混合的长波，并证明所需的反向不等式。\(T\varepsilon\to0\) 时，固定物理距离的慢变均值对局部重抽可以天然很稳定。该现象本身并不给出局域更新的统一物理谱隙。
