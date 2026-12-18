from app.db.database import ref_engine, result_engine
from app.db.models import RefBase, ResultBase


def main():
    RefBase.metadata.create_all(ref_engine)       # safe: never drops anything
    ResultBase.metadata.create_all(result_engine)


if __name__ == "__main__":
    main()