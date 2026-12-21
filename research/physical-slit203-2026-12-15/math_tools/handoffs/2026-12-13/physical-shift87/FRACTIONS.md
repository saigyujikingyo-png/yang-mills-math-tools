# 一根轴上所有小分母的共同费用

现在用前几页的实平移读法接同一提取的支撑相。\(R\) 是原空间边长，\(1\le t\le R/4\)，先固定 \(R,t\) 按十月历史细化。每一张第一层形状表都采用同一四维体积减法。令
\[
 U=tR^3 P(t,R,R,R)=\log Z(t,R,R,R),\qquad
 f(\theta)=Z_{\boldsymbol\theta}(t,R,R,R)/Z(t,R,R,R).
\]
这里的角度是周期比例，真实物理位移为 \(R\boldsymbol\theta\)。\(f\) 是热动量整数三元组在 \(\mathbb R^3/\mathbb Z^3\) 上的特征函数，**处处非负**，因为微观带实位移的原配分为正。记 \(-\log0=+\infty\)。

## 1　单个分母，另两向完全任意

若第一坐标约分后为 \(r/q,\ q\ge2\)，则
\[
               Z_{\boldsymbol\theta}\le Z(qt,R/q,R,R).          \tag{21}
\]
先按 [SEAM (1)](../physical-shear86/SEAM.md) 把 \(x\) 换成时间。若原时间缝同时移动其余两轴向量 \(b\)，则取 \(r'r=1\bmod q\)，新时间缝含位移 \((r't,r'b)\)，空间包含长 \(qt\) 并带 \(qb\) 的一根边以及两根普通 \(R\) 边。先取模去掉时间缝，**保留**空间倾斜。再将 \(qt\) 作时间，\(qb\) 此时也成为一道时间缝，可再次取模。这给 (21)。推导可先选相容整数格再用联合标号；另两角甚至可为无理数，由连续性得到。三轴都可作第一根。

置
\[
         u=\min(qt,R/q),\qquad v=\max(qt,R/q),\qquad uv=tR .
\]
对 \(t\le u\le v\le R\) 有
\[
 \boxed{\displaystyle
     \log Z(u,v,R,R)
          \le\left((t/u)^2+2t/R\right)U+
                         C\,t R(1+\log(R/t)).}                  \tag{22}
\]
常数沿两层形状聚点共同。这里 \(q\) 可以比 \(\sqrt{R/t}\) 大得多，所以不能简单把 \(u\) 选成 \(qt\)。

证明。记 \(p(x)=P(x,\infty,\infty,\infty)\)。先去掉最后两边带来的误差。按 [P3、P8](../../2026-12-12/physical-thermal85/PRESSURE.md)，对 \(s\ge t\) 有
\[
 0\le P(u,v,s,\infty)-P(u,v,\infty,\infty)\le C/s^2.
\]
确实，在 \(s=t\) 用 (P8)，再沿该根长轴用 (P3)。记 \(A(s)=P(u,v,s,s)-P(u,v,\infty,\infty)\)。以两个 \(s\) 分别为时间，热熵大于等于真空归一对数迹，故
\[
          s A'(s)\le -2A(s)+2C/s^2.
\]
用 \(A(t)\le C/t^2\) 积分得到 \(A(R)\le C'(1+\log(R/t))/R^2\)。普通形状在实紧区间局部 Lipschitz，上述同增两个周期的估计也可先逐根作有限差商，再以连续上端取极限。

再用 \(G_i(s)=s^4P(s^{\times i},\infty^{4-i})\)。与第 86 轮 [BALANCE](../physical-shear86/BALANCE.md) 的对数坐标记法相差一次变量替换。由 (P3)，
\[
           s G'_2(s)\le 4G_1(s),\qquad
              G_1(s)\le (s/t)^2 G_1(t)\quad(s\ge t).
\]
故 \(G_2(u)\le Ct^2+2(u/t)^2G_1(t)\)。以 \(v\) 作时间再用一次 (P3)，得
\[
 \begin{split}
 P(u,v,\infty,\infty)
  &\le p(u)+(u/v)^2 P(u,u,\infty,\infty)\\
  &\le [(t/u)^2+2(t/v)^2]p(t)+ C\,t^2/(uv)^2.
 \end{split}
\]
由 \(v^2\ge tR\) 和 \(p(t)\le U/(tR^3)\) 即得 (22)。若只用 \(G_2(u)\le C u^2\)，中间分母会丢掉一个 \(R\) 幂。

## 2　接指定相

设 \(t=t_R\sim C_0\log R\)，\(C_0>0\)。在同一提取里若某一支撑相在 \((0,g)\) 有正谱，且 \(C_0g<2\)，则对每个 \(K>1\)，充分大 \(R\) 的每一张内层形状聚点都有
\[
  \sup_{\substack{\text{至少一坐标有约分分母}\\
             2\le q\le R/(K t)}} f(\boldsymbol\theta)
          \le \exp[-c_{g,K} R^3e^{-g t}].                         \tag{23}
\]
因为 \(u/t\ge\min(2,K)\)，且由[原三圆低窗下端 (7)](../../2026-12-12/physical-cone83/CONE.md) 有 \(U\ge J_R(t)\ge c_g R^3e^{-g t}\)。严格的 \(C_0g<2\) 使其支配 \(tR(1+\log(R/t))\)。该推论对各盒的内层聚点分别成立，不把一个固定 \(q\) 的收敛速率外推到增长的分母。

因此只取**一根轴、一张圆和一次位移**就有如下充分条件。沿任一无界原盒列，取每盒一个 \(q\) 在 (23) 的范围内，平移一个坐标 \(R/q\)，另两根任取。若在任意深处细化上的真亲和度满足
\[
            -\log f\le R^{3-\gamma+o(1)},\qquad 0<\gamma\le2,
\]
则每个指定支撑相都有 \(\Delta_\xi\ge\gamma/C_0\)。取 \(q=\lfloor R/(Kt)\rfloor\) 只需平移约 \(K t\) 的物理距离，与三向 [BALANCE (59)](../physical-shear86/BALANCE.md) 的几何和指数各自计。这里使用 [READOUT](READOUT.md) 后，固定盒所需分母无须整除原空间格数，取最近合法平移即可。每个固定 \(R\) 必须能在任意深处验证或沿原内层极限验证，单次未定偏差的热链读数不能替代。

## 3　整表的必要均匀性

任取 \(q_i\le R/(Kt)\)，可给不同轴不同数，允许某个 \(q_i=1\)。由离散 Fourier 反演，任取余类 \(\mathbf r\)，
\[
 \left|\Pr(\forall i,\ m_i=r_i\bmod q_i)
                 -\frac1{q_1q_2q_3}\right|
              \le \exp[-c_{g,K} R^3 e^{-g t}].                   \tag{24}
\]
每个非平凡群元素至少有一坐标符合 (23)。还可在任意轴上指定**精确整数动量**，仅在余下坐标中作上述比较。此时均匀项改为所指定精确整数的联合概率除以其余模数积，误差仍是相同的绝对量。证明是在那几个精确坐标上用圆周积分，只有余下方向出现非平凡元素时才用 (23)。没有把小概率事件当作可免费条件化的事件。
