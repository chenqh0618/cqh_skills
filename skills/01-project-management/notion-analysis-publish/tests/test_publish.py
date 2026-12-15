"""Synthetic records and an in-memory upload receiver. No external writes."""
from email import policy
from email.parser import BytesParser
from io import BytesIO
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from uuid import UUID

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from match_task import decide
import upload_file


def url(i):
    return "https://app.notion.com/p/" + UUID(int=i).hex


def row(i, ids, topics=(1,)):
    return {"url": url(i), "主课题": [url(t) for t in topics], "分析单元编号": ids}


class MatchTests(unittest.TestCase):
    def check(self, *rows, query="E17"):
        return decide(dict(results=rows, has_more=False), url(1), query)

    def test_same_number_in_another_topic_or_longer_number(self):
        r = self.check(row(4,"E17",(2,)), row(5,"E170"), row(6,"E017"))
        self.assertEqual(r["action"],"create")

    def test_relation_encoding_and_unordered_unit_ids(self):
        entry = row(4,"E18、e17")
        entry["主课题"] = json.dumps([url(1)+"?pvs=4"])
        result = self.check(entry, query="E17, E18")
        self.assertEqual((result["action"],result["exact"]),("update",[url(4)]))

    def test_same_task_repeated_in_pagination(self):
        self.assertEqual(self.check(row(4,"E17"),row(4,"E17"))["action"],"update")

    def test_multiple_exact_or_ambiguous_related_tasks(self):
        self.assertEqual(self.check(row(4,"E17"),row(5,"E17"))["action"],"review")
        for record in (row(4,"E16、E17"),row(4,"E17",()),row(4,"E17",(1,2)),row(4,"")):
            with self.subTest(record=record):
                self.assertEqual(self.check(record)["action"],"review")

    def test_other_field_names_and_hyphenated_page_id(self):
        d = {"results":[{"url":url(9),"Topic":url(1),"Unit":"U-9"}],"has_more":False}
        result = decide(d,str(UUID(int=1)),"U-9","Topic","Unit")
        self.assertEqual(result["exact"],[url(9)])

    def test_incomplete_scope_fails_closed(self):
        for d in ({"results":[],"has_more":True},{"results":[]},
                  {"results":[{"url":url(3)}],"has_more":False}):
            with self.assertRaises(ValueError):
                decide(d,url(1),"E17")


class UploadTests(unittest.TestCase):
    def setUp(self):
        d = TemporaryDirectory()
        self.addCleanup(d.cleanup)
        self.path = Path(d.name)/"结果 图.png"
        self.path.write_bytes(b"\x89PNG\r\n\0\xff\x01")
        self.ticket = dict(upload_method="POST",upload_url="https://example.invalid/upload",
                           upload_headers={"authorization":"test-only"},content_type="image/png",
                           filename=self.path.name,upload_form_field="file",file_upload_id="test")
        self.receipt = dict(filename=self.path.name,file_upload_id="test",status="uploaded",
                            content_length=self.path.stat().st_size,markdown_source="file-upload://test",
                            suggested_markdown='<image source="file-upload://test" />')

    @patch("upload_file.build_opener")
    def test_file_sent_once_with_ticket_headers_and_exact_bytes(self, builder):
        send = builder.return_value.open
        send.return_value = BytesIO(json.dumps(self.receipt).encode())
        result = upload_file.upload(self.path,self.ticket)
        self.assertEqual(result["markdown_source"],"file-upload://test")
        self.assertNotIn("test-only",str(result))
        send.assert_called_once()
        req = send.call_args.args[0]
        self.assertEqual(req.get_method(),"POST")
        self.assertEqual(req.get_header("Authorization"),"test-only")
        raw = ("Content-Type: "+req.get_header("Content-type")+"\r\n\r\n").encode()+req.data
        part, = list(BytesParser(policy=policy.default).parsebytes(raw).iter_parts())
        self.assertEqual(part.get_param("name",header="content-disposition"),"file")
        self.assertEqual(part.get_filename(),self.path.name)
        self.assertEqual(part.get_payload(decode=True),self.path.read_bytes())
        self.assertIsNone(builder.call_args.args[0].redirect_request(None))

    @patch("upload_file.build_opener")
    def test_no_post_on_bad_ticket(self,builder):
        for key,bad in [("upload_method","PUT"),("filename","other.png"),
                        ("upload_url","http://example.invalid"),("upload_form_field","wrong")]:
            with self.assertRaises(ValueError):
                upload_file.upload(self.path,{**self.ticket,key:bad})
        builder.assert_not_called()

    @patch("upload_file.build_opener")
    def test_mismatched_receipt_is_not_retried(self,builder):
        send = builder.return_value.open
        send.return_value = BytesIO(json.dumps({**self.receipt,"content_length":0}).encode())
        with self.assertRaises(ValueError):
            upload_file.upload(self.path,self.ticket)
        send.assert_called_once()


if __name__ == "__main__":
    unittest.main()
