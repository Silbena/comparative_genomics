import argparse
import copy

class Node:
    def __init__(self):
        self.left = None
        self.right = None

    def __str__(self):
        if self.is_leaf():
            return ''
        return f'({self.left},{self.right})'

    def __iter__(self):
        counter = 1
        stack = [self]

        while stack:
            node = stack.pop()

            if node.is_leaf():
                yield node, counter
                counter += 1
            else:
                if node.left:
                    stack.append(node.left)
                if node.right:
                    if not node.left.is_leaf():
                        stack.append(node.right)

    def __hash__(self):
        if self.is_leaf():
            return hash('')

        left_hash = hash(self.left)
        right_hash = hash(self.right)

        ordered_hashes = sorted([left_hash, right_hash])
        return hash((ordered_hashes[0], ordered_hashes[1]))

    def __eq__(self, other):
        if not isinstance(other, Node):
            return False

        if self.is_leaf() and other.is_leaf():
            return True

        if self.is_leaf() != other.is_leaf():
            return False

        return (self.left == other.left and self.right == other.right) or \
               (self.left == other.right and self.right == other.left)

    def is_leaf(self):
        return self.left is None and self.right is None

    def bifurcate(self):
        assert self.left is None and self.right is None

        self.left = Node()
        self.right = Node()
        

def construct_tree_shapes(n: int):
    assert n > 0

    shapes = {1: {Node()}}

    for i in range(2, n + 1):
        shapes[i] = set()

        for shape in shapes[i - 1]:
            for _, leaf_nr in shape:
                new_shape = copy.deepcopy(shape)

                for new_leaf, new_leaf_nr in new_shape:
                    if new_leaf_nr == leaf_nr:
                        new_leaf.bifurcate()
                        break

                shapes[i].add(new_shape)

    return shapes[n]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        'n',
        type = int,
        help = 'number of leaves'
    )
    args = parser.parse_args()

    n = args.n
    try:
        shapes = construct_tree_shapes(n)
        for shape in shapes:
            print(shape)
    except AssertionError:
        print('The number of leaves must be greater than 0.')


if __name__ == '__main__':
    main()
