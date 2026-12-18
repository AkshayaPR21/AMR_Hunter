from contextlib import asynccontextmanager

from fastapi import FastAPI

from app.api.routes import genes, jobs
from app.db.database import result_engine
from app.db.models import ResultBase


@asynccontextmanager
async def lifespan(app: FastAPI):
    ResultBase.metadata.create_all(result_engine)
    yield


app = FastAPI(title="AMR Detector API", version="0.1", lifespan=lifespan)
app.include_router(jobs.router)
app.include_router(genes.router)


@app.get("/health")
def health():
    return {"status": "ok"}