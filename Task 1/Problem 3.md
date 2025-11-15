a
We will do a variant of the global alignment,
Because we must match the entirety of S1 and S2 to T
But only partially match T to S1 and S2
We will split the problem into 2
Matching S1 and Matching S2
Solving for S1 and S2 will be the almost the same.
Start from solving for S1
We now need to solve a problem that is between global to local alignment (matching the entirety of S to part of T)
We will do that by flooring to 0 the first row (if T is the columns)
(If the score is negative, we set it to 0, if positive we keep it positive)
This is because we want to ignore the starting gaps.
This will solve our problem because we have the optimal score in each cell of the matching of the sequence S and the suffix of sequence T.

We will look at the scores in the last row of the matrix, this is where we matched the entire sequence S to each middle part of sequence T.

We will do the same for S2 but we will reverse the sequence T and reverse the sequence S2
This is because our algorithm for S1 allows us to find what is the optimal alignment for S1 that ends in each char in the sequence T.

We want to know the same for S2 but where its starts, by reversing the sequences we get the starting point of S2 instead of the end point.

We will shift left the last row of the solution for S2 to align it with the solution for S1
We will then add the two rows cell by cell,
The score in each cell will be the optimal alignment of S1 that ends in cell i plus the optimal alignment of S2 that starts in cell i+L
Choosing the cell with the highest score will allow us to find the optimal solution to our problem.
tracing back our solution will be the same as tracing back local alignment, but reaching the first row instead of stopping at 0.

b
We have a solution in O(mn) to finding the optimal for known L
We will do something similar,
We reach the point where we have the two rows for S1 and S2(reversed) optimal scores

We will sort the last row of S1, saving for each cell its original index
We will then iterate over this new array until we are sure we have the optimal solution.
We will look from the first element original index in the sorted array forward in the S2 row
We will find the maximum value.
We now know that for the next element in the sorted array the optimal solution could only be before the original index of the previous value in the sorted array. otherwise we would have chose that already and got a better score then possible with the next option.
We will look at those options (That are after the current option and the previous one)
We will do so until we looked at all the options in S2 (That means we reached the cell in S1 that has the original index 1)
We only need O(m) time because we either cover at least one cell in S2 or we cover once cell in S1 (We cover 1 cell in S1 each time anyways because we advance the array) and we never look at the same cell twice.

This causes our search to be O(m) time where m is the length of the longer sequence
Once we found for each cell its optimal twin, we will add them to a score and chose the maximum score,
From there we will do the same thing we did in a to find the alignments.

So in total we reach O(mn) time complexity.

Clear information:
We will have 2 matrixes, 1 for S1 and one for S2
We will the sequences S2, T in the matrix for S2
We will keep the sequences S1, T the same in the matrix for S1
The first row in each matrix will be set to 0
We will then continue our computation as normal as in global alignment.

Our alignments will be in the last row.
We then need to find the L that will be the most optimal.
We have two arrays S1 last row and S2 last row (Denoted S1, S2)
We sort S1 (Saving the original index of each cell)
We then do:
min_index = inf
maximal_score = -inf
maximal_score_index = inf
for value, original_index in S1:
	if original_index > min_index:
		continue
	for i in range(original_index, min(min_index, |S2|)):
		score, score_index = look_for_maximal_score()
	if score > maximal_score
		maximal_score = score
		maximal_score_index = score_index
	if original_index < min_index:
		min_index = original_index

As we can see:
We advance each time in S1 one time so we have maximum of |S1| steps (Which is m)
We never search the same element in S2 twice because we chose the minimum from min_index to |S2| and original_index is lower then min_index.