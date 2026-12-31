# 第 241 轮　交叉核对及复算

2026-12-27。条件部分沿 [LP11](README.md) 同一原历史，相同外盒与内格，逐次预定有限菜单。保留普通 S1、标准热秩有界、正峰与所有横轴首分量固定开窗消失的合取。各有限表引理本身可单用。

| 文件 | 输入与输出 | 交叉核对点 |
|---|---|---|
| [LP1–27](README.md) | 两份条件补全，真实闭环。低份额和单带有符号估计 | LP7 拼接只扣一次端对 KL。两片的长回程仅在 LP23 中对角上控 |
| [LP28–47](README.md) | 有符号分离秩、单个交叉端及任意割的低分位 | LP33 各前缀先换第一边缘，总 KL 只付一次。LP43 的二点极限取正相关趋一。LP47 条件类型可以稀有 |
| [CAS](../physical-cascade241/README.md) | 两份独立原圆，一次预见性细分的全部段 | 任意交叉分割须另分配错误，不能混用当前分割和历史段 |
| [CLR](../physical-column241/README.md) | 另假定可恢复，考察固定一行的单份热浴。消失宽度的局部插入接开段条件 | CLR24g 两向换律只对局部误差用，标记不冒充原相 |
| [RSV](../physical-resolvent241/README.md) | 真短臂的有限秩上包，普通横迹和低能压缩 | 单臂比较须保留补带，横迹的余长单调只对相同插入作 |
| [RSE](../physical-resolvent241/Extra.md) | 真圆两端留段，固定格高。给补弧后仍能用逐内片开窗 | 在 [EA10](../physical-arms204/README.md) 的外部中含两张完整端片。按真实联合律保留，余弧不拆 |

从项目根执行。Lean 入口需要冻结项目已编译的依赖库，只读其工具链版本及依赖，不向其中写入。

~~~sh
for name in loops cascade column resolvent
do
  OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-"$name"241/check.py --lean
done
~~~

逐名查验允许的三项标准公理并将警告作错。四份按序为 42、42、42、57 项，共 183 项。物理桥、算子极限和连续换律仍以纸面论证为准。

本轮工具订阅同前轮。沿用 [OpenAI 数学提交](https://github.com/openai/math/commit/0364b3e06d1c3b91010358658966a9ae79491f15)、[候选筛选记录](../physical-prefix229/WATCH.md) 和 [Astra Pro 查询范围](../physical-collar212/WATCH.md)。本轮 LP 取整向量等范数的思路只用逐位无进位及平方和，正文给出完整证明。物理结果不依赖外部尚未独核的声称。
