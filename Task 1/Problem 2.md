##### develop a space-efficient version for the Smith-Waterman algorithm for finding a maximum score local alignment.
> Explain shortly why the technique used for global alignment cannot be used __as is__ in the case of local alignment.

In the global alignment problem we know for sure that the sequence must go through the middle, as we must align the entire sequences.

In the local alignment problem this assumption might not be correct.
as the local alignment doesn't have to align the entire sequence and more specifically doesn't have to align the middle of the sequence.

> Suggest a linear-space version for the Smith-Waterman algorithm. Describe your algorithm in full detail.

The algorithm of the global alignment can be changed slightly to allow us to find the local alignment.

We will remember that the algorithm for global alignment firstly finds the optimal alignment score without finding the alignment.
We will do the same but instead of only saving one row (or column the shorter of the two)
We will save one row (The sliding window), and 3 more integers, the max score, Its x location, and y location.

We will do the same algorithm as we did for global alignment (Flooring to 0 if negative), finding the optimal spot and updating it as needed.

We now can shorten the rows and columns to make this square the bottom right corner.

We then have a new problem.
Does the starting point is:
1. Before the middle.
2. On the middle.
3. After the middle.

We will do a variant of the global alignment solution.

We will save the scores of the middle (Flooring to 0 if negative).
And then for the other half, we will save two sliding windows (3 windows in total, 1 of them is the middle)

1 of the windows will be the normal windows score, and the other window will be a pointer to the middle row, or if we reached a negative value, a pointer to the value that was floored to 0.

This way when we reach the end (The bottom right of the smaller grid)
We have a pointer to either, the location in the middle where the alignment passes through.
Or a pointer to the start of the alignment.
This way in the worst case we split the problem into 2 quarters (If the pointer points to the middle)
Or to a single quarter (If the pointer points past the middle)

And we can now recursively continue to find the entire alignment.

> Prove the correctness of your suggested algorithm and analyze its complexity. You may assume correctness and use the complexity bounds proven for all algorithms taught in class.

Because any action we do only adds at most a constant multiplicative amount of data saved to the original global alignment algorithm, and the original algorithm had O(min(n,m)) space complexity, we too have O(min(n,m)) space complexity.

Because any action in our iteration has a constant amount of action (Update a pointer, floor a value, sum squares) and our iteration is in the worst case the same as in the original global alignment algorithm, and the original algorithm has O(n\*m) time complexity, our algorithm too has O(n\*m) time complexity.
(The reason its in the worst case the same is because in the original algorithm we always cut the problem down to two quarters and in our solution it might be cut down to 1 quarter if the alignment is not passing through that parts middle)