from src.powerflow import Powerflow, Parser

if __name__ == '__main__':
    parser = Parser()
    parser.parse('data/ieee14cdf.txt')
